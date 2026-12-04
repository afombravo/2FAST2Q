"""Check the seed-filtered matcher against a brute-force reference that compares every guide.

The seed index is only a pre-filter: it must never hide a guide that is within the
mismatch limit, otherwise an ambiguous read could be assigned (or a match missed).
"""
import random

import pytest

from fast2q.inputs import Features
from fast2q.matching import binary_converter, find_guide


def contained_mismatches(guide_component, read_component):
    """Fewest mismatches of the guide component at any position inside the read component."""
    best = None
    for offset in range(len(read_component) - len(guide_component) + 1):
        mismatches = sum(
            guide_base != read_base or guide_base == "N" or read_base == "N"
            for guide_base, read_base in zip(guide_component, read_component[offset:])
        )
        best = mismatches if best is None else min(best, mismatches)
    return best


def reference_assignment(read, guides, max_mismatch):
    """
    Assignment rule, written out plainly:
    for mismatch level 0, 1, ..., max_mismatch: collect every guide within that many
    mismatches. If none, try the next level. Otherwise keep the longest of them; if
    exactly one guide has that length it is assigned, if several do the read is discarded.
    """
    read_components = read.split(":")
    distances = {}
    for guide in guides:
        guide_components = guide.split(":")
        if len(guide_components) != len(read_components) or any(
            len(g) > len(r) for g, r in zip(guide_components, read_components)
        ):
            continue
        distances[guide] = sum(
            contained_mismatches(g, r) for g, r in zip(guide_components, read_components)
        )

    for level in range(max_mismatch + 1):
        matched = [guide for guide, distance in distances.items() if distance <= level]
        if not matched:
            continue
        longest = max(len(guide.replace(":", "")) for guide in matched)
        best = [guide for guide in matched if len(guide.replace(":", "")) == longest]
        return (best[0], level) if len(best) == 1 else (None, "ambiguous")
    return None, None


def mutate(sequence, count, rng, alphabet="ACGT"):
    bases = list(sequence)
    for position in rng.sample(range(len(bases)), min(count, len(bases))):
        bases[position] = rng.choice([b for b in alphabet if b != bases[position]])
    return "".join(bases)


def make_guides(rng, lengths, count):
    """Guides that are often 1-2 mismatches apart, so ambiguous reads are common."""
    guides = set()
    while len(guides) < count:
        if guides and rng.random() < 0.5:
            parent = rng.choice(sorted(guides))
            child = mutate(parent, rng.choice([1, 2]), rng)
            if rng.random() < 0.3 and len(child) > 4:  # nested shorter guide
                start = rng.randrange(len(child) - 3)
                child = child[start:start + rng.randint(4, len(child) - start)]
        else:
            child = "".join(rng.choice("ACGT") for _ in range(rng.choice(lengths)))
        if rng.random() < 0.05:
            child = mutate(child, 1, rng, alphabet="N")
        guides.add(child)
    return sorted(guides)


@pytest.mark.parametrize("max_mismatch", [0, 1, 2, 3])
@pytest.mark.parametrize("components", [1, 2])
def test_seed_filtered_matching_equals_brute_force(max_mismatch, components):
    rng = random.Random(max_mismatch * 10 + components)
    if components == 1:
        guides = make_guides(rng, lengths=[6, 8, 10], count=60)
        window = (10,)
    else:
        first = make_guides(rng, lengths=[5, 7], count=12)
        second = make_guides(rng, lengths=[4, 6], count=8)
        guides = sorted({f"{rng.choice(first)}:{rng.choice(second)}" for _ in range(60)})
        window = (7, 6)

    features = {guide: Features(guide, 0) for guide in guides}
    index = binary_converter(features, max_mismatch=max_mismatch)
    outcomes = {"assigned": 0, "ambiguous": 0, "none": 0}

    for _ in range(1500):
        parts = []
        source = rng.choice(guides).split(":")
        for component, width in zip(source, window):
            component = mutate(component, rng.choice([0, 0, 1, 2, 3, 4]), rng, alphabet="ACGTN")
            pad = width - len(component)
            left = rng.randint(0, pad)
            parts.append(
                "".join(rng.choice("ACGT") for _ in range(left))
                + component
                + "".join(rng.choice("ACGT") for _ in range(pad - left))
            )
        read = ":".join(parts)

        expected_guide, expected_level = reference_assignment(read, guides, max_mismatch)

        found = find_guide(read, list(range(1, max_mismatch + 1)),
                           {"failed_reads": set(), "passed_reads": {}}, index)

        if expected_guide is None:
            assert found is None, (read, expected_level, found)
            outcomes["ambiguous" if expected_level == "ambiguous" else "none"] += 1
        else:
            assert found == (expected_guide, expected_level), (read, expected_guide, found)
            outcomes["assigned"] += 1

    # The random reads must exercise both assignments and ambiguous discards to mean anything.
    assert outcomes["assigned"] and outcomes["ambiguous"], outcomes
