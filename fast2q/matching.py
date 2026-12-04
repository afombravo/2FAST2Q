"""Guide indexing and feature-to-read matching."""
import numpy as np

from .inputs import extraction_positions
from .sequence import _encode_feature_segments, _mismatch_count, cached_njit


def configure_feature_lengths(param, features):
    """
    Infer per-component extraction lengths when Counter mode uses Auto.

    Only guides with one component per extraction position are used, so standalone
    guides (the multi-feature fallback) do not widen the first position.
    """
    param["component_lengths"] = None
    if param.get("Running Mode") != "C" or param.get("length") is not None:
        return param

    positions = extraction_positions(param)
    full_guides = [sequence for sequence in features if sequence.count(":") + 1 == positions]
    maximum_lengths = []
    for sequence in full_guides or features:
        for component_index, component in enumerate(sequence.split(":")):
            if component_index == len(maximum_lengths):
                maximum_lengths.append(len(component))
            else:
                maximum_lengths[component_index] = max(
                    maximum_lengths[component_index], len(component)
                )

    if not maximum_lengths:
        raise ValueError("Cannot infer feature length from an empty feature list")

    param["component_lengths"] = tuple(maximum_lengths)
    param["length"] = max(maximum_lengths)
    return param


def _component_read_length(param, component_index):
    """Get a per-guide-component length or the explicitly configured length."""
    component_lengths = param.get("component_lengths")
    if component_lengths is not None and component_index < len(component_lengths):
        return component_lengths[component_index]
    return param["length"]


class _BinaryFeatureIndex(dict):
    """Feature matrices grouped by component lengths, plus a seed lookup for mismatch candidates."""

    def __init__(self):
        super().__init__()
        self.seed_index = {}
        self.seed_lengths = {}
        self.fallback_rows = []
        self.ordered_groups = ()


def binary_converter(features, max_mismatch=0):
    """
    Encode colon-separated DNA feature components as base-code matrices.

    Parameters
    ----------
    features : dict
        Dictionary of DNA sequences to be converted into binary format.

    Returns
    -------
    dict
        Dictionary-compatible index with feature matrices grouped by
        component lengths and exact-seed lookup tables for candidate pruning.
    """

    grouped_features = {}
    for sequence in features:
        codes, component_lengths = _encode_feature_segments(sequence)
        grouped_features.setdefault(component_lengths, []).append((sequence, codes))

    container = _BinaryFeatureIndex()
    seed_lengths = {}
    for component_lengths, entries in grouped_features.items():
        matrix = np.ascontiguousarray(np.stack([codes for _, codes in entries]), dtype=np.uint8)
        feature_keys = tuple(sequence for sequence, _ in entries)
        container[component_lengths] = (matrix, feature_keys)

        for row_index, (sequence, _) in enumerate(entries):
            components = sequence.upper().split(":")
            total_length = sum(component_lengths)
            if total_length <= max_mismatch:
                # With no more seed blocks than feature bases, a short feature can
                # have every base mismatching while still meeting a large limit.
                container.fallback_rows.append((component_lengths, row_index))

            for component_index, component in enumerate(components):
                block_count = min(max_mismatch + 1, len(component))
                block_size, extra_bases = divmod(len(component), block_count)
                position = 0
                for block_index in range(block_count):
                    current_size = block_size + (block_index < extra_bases)
                    seed = component[position:position + current_size]
                    position += current_size

                    # N always contributes a mismatch, including N versus N, so
                    # a seed containing N can never establish an exact candidate.
                    if "N" in seed:
                        continue
                    seed_key = (component_index, current_size, seed)
                    container.seed_index.setdefault(seed_key, []).append(
                        (component_lengths, row_index)
                    )
                    seed_lengths.setdefault(component_index, set()).add(current_size)

    container.seed_lengths = {
        component_index: tuple(sorted(lengths))
        for component_index, lengths in seed_lengths.items()
    }
    container.ordered_groups = tuple(
        sorted(container, key=lambda lengths: (-sum(lengths), lengths))
    )
    return container


@cached_njit
def _matrix_feature_match(
    feature_matrix,
    read,
    feature_component_lengths,
    read_component_lengths,
    candidate_rows,
    mismatch,
):
    """Return the unique matching row, or -1/-2 for no/ambiguous match."""
    found = -1
    for candidate_index in range(candidate_rows.size):
        row_index = candidate_rows[candidate_index]
        feature_offset = 0
        read_offset = 0
        mismatch_count = 0

        for component_index in range(len(feature_component_lengths)):
            component_length = feature_component_lengths[component_index]
            read_component_length = read_component_lengths[component_index]
            best_component_mismatches = mismatch + 1

            for position in range(read_component_length - component_length + 1):
                component_mismatches = _mismatch_count(
                    feature_matrix[row_index],
                    read,
                    feature_offset,
                    read_offset + position,
                    component_length,
                    mismatch,
                )
                if component_mismatches < best_component_mismatches:
                    best_component_mismatches = component_mismatches
                if best_component_mismatches == 0:
                    break

            mismatch_count += best_component_mismatches
            if mismatch_count > mismatch:
                break
            feature_offset += component_length
            read_offset += read_component_length

        if mismatch_count <= mismatch:
            if found >= 0:
                return -2
            found = row_index
    return found


def _seed_candidate_rows(binary_features, read_components):
    """Find feature rows sharing at least one exact, mismatch-safe seed."""
    read_lengths = tuple(len(component) for component in read_components)
    candidates = {}

    for component_index, component in enumerate(read_components):
        for seed_length in binary_features.seed_lengths.get(component_index, ()):
            if seed_length > len(component):
                continue
            for start in range(len(component) - seed_length + 1):
                seed = component[start:start + seed_length]
                if "N" in seed:
                    continue
                for component_lengths, row_index in binary_features.seed_index.get(
                    (component_index, seed_length, seed), ()
                ):
                    if len(component_lengths) != len(read_lengths):
                        continue
                    if all(
                        feature_length <= read_length
                        for feature_length, read_length in zip(
                            component_lengths, read_lengths
                        )
                    ):
                        candidates.setdefault(component_lengths, set()).add(row_index)

    for component_lengths, row_index in binary_features.fallback_rows:
        if len(component_lengths) == len(read_lengths) and all(
            feature_length <= read_length
            for feature_length, read_length in zip(component_lengths, read_lengths)
        ):
            candidates.setdefault(component_lengths, set()).add(row_index)

    return candidates


def features_all_vs_all(binary_features, read, mismatch, read_components, candidate_rows_by_group):
    """
    Find the longest guide contained in the read within a mismatch threshold.

    Parameters
    ----------
    binary_features : _BinaryFeatureIndex
        Feature matrices and their seed lookup index.
    read : numpy.ndarray
        Base codes of the read components concatenated (see _encode_feature_segments).
    mismatch : int
        Maximum number of mismatches allowed.
    read_components : tuple of str
        Upper-case read components (split on ':').
    candidate_rows_by_group : dict
        Seed-compatible candidate rows per feature group (see _seed_candidate_rows).

    Returns
    -------
    tuple[str or None, bool]
        (feature, ambiguous). feature is None when nothing matches or when
        equally long guides tie; ambiguous is True in the tie case.
    """
    read_component_lengths = tuple(len(component) for component in read_components)
    best_total_length = -1
    best_feature = None
    ambiguous_best_length = False

    for component_lengths in binary_features.ordered_groups:
        total_length = sum(component_lengths)
        if best_total_length >= 0 and total_length < best_total_length:
            break
        rows = candidate_rows_by_group.get(component_lengths)
        if not rows:
            continue

        feature_matrix, feature_keys = binary_features[component_lengths]
        candidate_rows = np.fromiter(sorted(rows), dtype=np.int64, count=len(rows))
        matched_row = _matrix_feature_match(
            feature_matrix,
            read,
            component_lengths,
            read_component_lengths,
            candidate_rows,
            mismatch,
        )
        if matched_row == -2:
            if best_total_length < 0:
                best_total_length = total_length
                ambiguous_best_length = True
            elif total_length == best_total_length:
                ambiguous_best_length = True
        elif matched_row >= 0:
            if total_length > best_total_length:
                best_total_length = total_length
                best_feature = feature_keys[matched_row]
                ambiguous_best_length = False
            elif total_length == best_total_length:
                ambiguous_best_length = True

    if best_feature is not None and not ambiguous_best_length:
        return best_feature, False
    return None, ambiguous_best_length


def find_guide(seq, mismatch, reads_stats, binary_features):
    """
    Find the guide a read sequence is assigned to, without counting it.

    Mismatch levels 0, 1, ..., max are tried in order (level 0 finds guides
    contained exactly in a longer window). The first level with any match decides:
    the longest matching guide is assigned, and a tie at that length means no
    assignment. Only guides with the same number of ':' components as `seq` are
    considered. Results are cached per sequence in reads_stats["passed_reads"]
    ({sequence: (guide, mismatches)}) and reads_stats["failed_reads"] (set).

    Parameters
    ----------
    seq : str
        Upper-case read sequence (components joined with ':').
    mismatch : list of int
        Mismatch levels above 0 to try, e.g. [1, 2].
    reads_stats : dict
        The passed/failed read caches.
    binary_features : _BinaryFeatureIndex
        Guide index from binary_converter.

    Returns
    -------
    tuple or None
        (guide sequence, mismatches) or None when nothing (or more than one guide) matches.
    """
    if seq in reads_stats["failed_reads"]:
        return None
    cached = reads_stats["passed_reads"].get(seq)
    if cached is not None:
        return cached

    read, _ = _encode_feature_segments(seq, strict=False)
    read_components = tuple(seq.split(":"))
    candidate_rows = _seed_candidate_rows(binary_features, read_components)
    for miss in [0] + mismatch:
        feature, ambiguous = features_all_vs_all(
            binary_features, read, miss, read_components, candidate_rows
        )
        if feature is not None:
            reads_stats["passed_reads"][seq] = (feature, miss)
            return feature, miss
        if ambiguous:
            # A more permissive threshold cannot resolve a tie already present
            # at a lower mismatch count.
            break

    reads_stats["failed_reads"].add(seq)
    return None
