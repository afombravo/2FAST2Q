"""Run-level QC figures for 2FAST2Q.

Every figure is built from plain inputs:
  samples : list of dicts with keys name, reads, perfect, mismatch, not_aligned, quality_failed, not_found
  counts  : numpy array (features x samples) of reads per feature

matplotlib is imported only inside make_plots, so worker processes never load it.
"""
import warnings

import numpy as np

# Colours. The five read-fate fills were checked pairwise (adjacent in the stack) for
# colour-vision deficiency: OKLab delta E >= 16 under simulated protan/deutan vision
# (and >= 16 for normal vision); the labels on each fill have contrast >= 5.7.
INK = "#191919"
INK_SECONDARY = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
SURFACE = "#ffffff"
SERIES = "#257de0"
READ_FATES = [  # (stats key, legend label, fill, label ink on the fill)
    ("perfect", "Aligned, no mismatches", "#1b64be", "#ffffff"),
    ("mismatch", "Aligned with mismatches", "#84b9f3", INK),
    ("not_aligned", "Passed quality, not aligned", "#666666", "#ffffff"),
    ("quality_failed", "Failed quality", "#9b9b9b", INK),
    ("not_found", "Feature not found", "#d0d0d0", INK),
]
HEATMAP = ["#f5f9fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]

STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Segoe UI", "Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9,
    "text.color": INK,
    "axes.labelcolor": INK_SECONDARY,
    "axes.edgecolor": AXIS,
    "axes.linewidth": 0.8,
    "axes.titlesize": 10,
    "axes.titleweight": "semibold",
    "axes.titlelocation": "left",
    "axes.titlepad": 8,
    "xtick.color": INK_SECONDARY,
    "ytick.color": INK_SECONDARY,
    "xtick.labelcolor": INK_SECONDARY,
    "ytick.labelcolor": INK,
    "xtick.major.size": 0,
    "ytick.major.size": 0,
    "axes.grid": False,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "legend.frameon": False,
    "legend.fontsize": 8.5,
    "figure.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
}
DPI = 200


def compact(value):
    """1,284 -> 1,284 ; 12,900 -> 12.9K ; 6,691,527 -> 6.7M"""
    value = float(value)
    for limit, suffix in ((1e9, "B"), (1e6, "M"), (1e4, "K")):
        if abs(value) >= limit:
            divisor = limit if suffix != "K" else 1e3
            scaled = value / divisor
            text = f"{scaled:.0f}" if abs(scaled) >= 100 else f"{scaled:.1f}".rstrip("0").rstrip(".")
            return text + suffix
    return f"{value:,.0f}"


def gini(values):
    """Gini index of reads across features: 0 = perfectly even, 1 = all reads in one feature."""
    values = np.sort(np.asarray(values, dtype=float))
    total = values.sum()
    if values.size == 0 or total == 0:
        return float("nan")
    cumulative = np.cumsum(values)
    return float((values.size + 1 - 2 * (cumulative / total).sum()) / values.size)


def library_metrics(counts):
    """Per-sample feature-level metrics (columns of counts)."""
    metrics = []
    for column in counts.T:
        metrics.append({
            "zero_features": int((column == 0).sum()),
            "zero_percent": 100.0 * (column == 0).mean() if column.size else float("nan"),
            "gini": gini(column),
            "median_reads": float(np.median(column)) if column.size else float("nan"),
        })
    return metrics


def _row_height(n_samples):
    return max(1.6, 0.32 * n_samples + 0.9)


def _style_axis(ax, grid_axis="x"):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.grid(True, axis=grid_axis)
    ax.set_axisbelow(True)


def _sample_axis(ax, names):
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names)
    ax.set_ylim(len(names) - 0.5, -0.5)  # first sample on top


def read_summary(plt, samples, path):
    """Reads per sample and where they went (100% stacked)."""
    names = [s["name"] for s in samples]
    n = len(names)
    totals = np.array([s["reads"] for s in samples], dtype=float)
    fig, (ax_total, ax_fate) = plt.subplots(
        1, 2, figsize=(10, _row_height(n) + 0.8), sharey=True,
        gridspec_kw={"width_ratios": [1, 2.6], "wspace": 0.14})
    bar = 0.62

    ax_total.barh(range(n), totals, height=bar, color=SERIES, linewidth=0)
    for y, total in enumerate(totals):
        ax_total.text(total, y, f" {compact(total)}", va="center", ha="left", color=INK, fontsize=8.5)
    ax_total.set_xlim(0, totals.max() * 1.25 if totals.max() > 0 else 1)
    ax_total.xaxis.set_major_locator(plt.MaxNLocator(nbins=4, prune="upper"))
    ax_total.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: compact(v) if v else "0"))
    ax_total.set_title("Reads per sample", pad=36)
    _style_axis(ax_total)
    _sample_axis(ax_total, names)

    left = np.zeros(n)
    safe_totals = np.where(totals > 0, totals, 1)
    for key, label, fill, label_ink in READ_FATES:
        share = 100 * np.array([s[key] for s in samples], dtype=float) / safe_totals
        ax_fate.barh(range(n), share, left=left, height=bar, color=fill, label=label,
                     edgecolor=SURFACE, linewidth=1.2)
        for y, (start, width) in enumerate(zip(left, share)):
            if width >= 9:  # only where the label fits comfortably
                ax_fate.text(start + width / 2, y, f"{width:.0f}%", va="center", ha="center",
                             color=label_ink, fontsize=7.5)
        left += share
    ax_fate.set_xlim(0, 100)
    ax_fate.set_xticks([0, 25, 50, 75, 100])
    ax_fate.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax_fate.set_title("Where the reads went", pad=36)
    _style_axis(ax_fate)
    ax_fate.tick_params(axis="y", length=0)
    ax_fate.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, handlelength=1, handleheight=1,
                   borderaxespad=0.3, columnspacing=1.4, labelspacing=0.3)
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def _distinct_values_kde(values, coords):
    """
    The Gaussian KDE of matplotlib's violinplot (mlab.GaussianKDE, Scott's factor), summed
    over the distinct values with their counts instead of over every value: the same curve,
    but a library with a million features has only a few thousand distinct read counts.
    """
    distinct, weights = np.unique(values, return_counts=True)
    variance = np.cov(values, rowvar=1, bias=False) * np.power(values.size, -1. / 5) ** 2
    density = [np.sum(weights * np.exp(-((distinct - coord) ** 2) / variance / 2.0)) for coord in coords]
    return np.array(density) / (np.sqrt(2 * np.pi * variance) * values.size)


def feature_distribution(plt, names, counts, path):
    """Reads per feature for every sample, on a log axis, with the median depth."""
    n = len(names)
    fig, ax = plt.subplots(figsize=(8, _row_height(n) + 0.6))
    positive = [np.log10(column[column > 0]) for column in counts.T]
    drawable = [i for i, values in enumerate(positive) if values.size > 1 and np.ptp(values) > 0]
    if drawable:
        import matplotlib
        from matplotlib import cbook
        version = tuple(int(part) for part in matplotlib.__version__.split(".")[:2])
        horizontal = {"orientation": "horizontal"} if version >= (3, 10) else {"vert": False}
        # ax.violinplot, with its density estimate computed over distinct values
        stats = cbook.violin_stats([positive[i] for i in drawable], _distinct_values_kde, points=120)
        parts = ax.violin(stats, positions=drawable, widths=0.8, showextrema=False, **horizontal)
        for body in parts["bodies"]:
            body.set_facecolor(SERIES)
            body.set_alpha(0.22)
            body.set_edgecolor("none")
    for y, values in enumerate(positive):
        if values.size == 0:
            continue
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.hlines(y, q1, q3, color=SERIES, linewidth=3.5, capstyle="round")
        ax.plot(median, y, "o", color=SERIES, markersize=5.5, markeredgecolor=SURFACE, markeredgewidth=1.5)
    ax.set_xlabel("Reads per feature (log scale; features with zero reads not shown)")
    top = max((values.max() for values in positive if values.size), default=1)
    ax.set_xlim(left=-0.05, right=top + 0.1)
    ticks = range(0, int(np.floor(top)) + 1)
    ax.set_xticks(list(ticks))
    ax.set_xticklabels([compact(10 ** t) for t in ticks])
    _style_axis(ax)
    _sample_axis(ax, names)
    ax.set_title("Reads per feature (dot: median, bar: middle 50% of features)")
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def library_qc(plt, names, metrics, path):
    """Small multiples of per-sample library metrics."""
    n = len(names)
    panels = [
        ("zero_percent", "Features with zero reads", lambda v: f"{v:.1f}%", 100),
        ("gini", "Gini index (0 = even, 1 = uneven)", lambda v: f"{v:.2f}", 1),
        ("median_reads", "Median reads per feature", compact, None),
    ]
    fig, axes = plt.subplots(1, len(panels), figsize=(10, _row_height(n) + 0.6), sharey=True,
                             gridspec_kw={"wspace": 0.12})
    for ax, (key, title, fmt, upper) in zip(axes, panels):
        values = np.array([m[key] for m in metrics], dtype=float)
        ax.barh(range(n), np.nan_to_num(values), height=0.62, color=SERIES, linewidth=0)
        finite = values[np.isfinite(values)]
        limit = upper if upper else (finite.max() * 1.3 if finite.size and finite.max() > 0 else 1)
        if upper is not None and finite.size:
            limit = min(upper, max(finite.max() * 1.3, upper * 0.05))
        ax.set_xlim(0, limit)
        for y, value in enumerate(values):
            if np.isfinite(value):
                ax.text(value, y, f" {fmt(value)}", va="center", ha="left", fontsize=8, color=INK)
        ax.set_title(title, fontsize=9.5)
        if key == "zero_percent":
            ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
        if key == "median_reads":
            ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: compact(v) if v else "0"))
        _style_axis(ax)
        _sample_axis(ax, names)
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def similarity_order(correlation):
    """
    Order samples so that similar ones sit next to each other (average-linkage
    clustering on 1 - correlation). When two groups merge they are flipped as
    needed so that the most similar samples meet at the join.
    """
    n = correlation.shape[0]
    distance = 1.0 - np.asarray(correlation, dtype=float)
    clusters = {i: [i] for i in range(n)}
    linkage = distance.copy()
    np.fill_diagonal(linkage, np.inf)
    active = list(range(n))
    while len(active) > 1:
        sub = linkage[np.ix_(active, active)]
        i, j = np.unravel_index(np.argmin(sub), sub.shape)
        a, b = active[i], active[j]
        left, right = clusters[a], clusters[b]
        joined = min(
            (left + right, left + right[::-1], left[::-1] + right, left[::-1] + right[::-1]),
            key=lambda order: distance[order[len(left) - 1], order[len(left)]],
        )
        size_a, size_b = len(left), len(right)
        for k in active:  # average linkage (Lance-Williams update)
            if k not in (a, b):
                linkage[a, k] = linkage[k, a] = (size_a * linkage[a, k] + size_b * linkage[b, k]) / (size_a + size_b)
        clusters[a] = joined
        del clusters[b]
        active.remove(b)
    return clusters[active[0]]


def sample_correlation(plt, names, counts, path, max_features=50000):
    """Pearson correlation of log counts-per-million between samples."""
    from matplotlib.colors import LinearSegmentedColormap

    n = len(names)
    if n < 2:
        return False
    if counts.shape[0] > max_features:  # Extract and Count can produce millions of sequences
        keep = np.argsort(counts.sum(axis=1))[-max_features:]
        counts = counts[keep]
    totals = counts.sum(axis=0)
    cpm = counts / np.where(totals > 0, totals, 1) * 1e6
    with np.errstate(divide="ignore", invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # samples without reads: no correlation (set to 0 below)
        correlation = np.corrcoef(np.log10(cpm + 1).T)
    correlation = np.nan_to_num(correlation, nan=0.0)
    order = similarity_order(correlation)
    correlation = correlation[np.ix_(order, order)]
    names = [names[i] for i in order]
    low = np.floor(min(correlation.min(), 0.9) * 10) / 10
    size = max(3.6, 0.34 * n + 1.6)
    fig, ax = plt.subplots(figsize=(size + 0.9, size))
    cmap = LinearSegmentedColormap.from_list("ramp", HEATMAP)
    image = ax.imshow(correlation, cmap=cmap, vmin=low, vmax=1, interpolation="nearest")
    ax.set_xticks(range(n))
    ax.set_xticklabels(names, rotation=90, color=INK)
    ax.set_yticks(range(n))
    ax.set_yticklabels(names)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xticks(np.arange(-0.5, n, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n, 1), minor=True)
    ax.grid(which="minor", color=SURFACE, linewidth=1.5)
    ax.tick_params(which="minor", length=0)
    if n <= 12:
        midpoint = (low + 1) / 2
        for i in range(n):
            for j in range(n):
                ax.text(j, i, f"{correlation[i, j]:.2f}", ha="center", va="center", fontsize=7,
                        color="#ffffff" if correlation[i, j] > midpoint else INK)
    bar = fig.colorbar(image, ax=ax, fraction=0.04, pad=0.02)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, labelcolor=INK_SECONDARY)
    ax.set_title("Sample correlation of normalized reads, similar samples grouped\n"
                 "(Pearson on log10 reads per million + 1)", linespacing=1.4)
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    return True


def make_plots(samples, counts, prefix):
    """Write all QC figures as <prefix>_<figure>.png and return the library metrics."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = [s["name"] for s in samples]
    counts = np.asarray(counts, dtype=float).reshape(-1, len(names))
    metrics = library_metrics(counts)
    with plt.rc_context(STYLE):
        read_summary(plt, samples, f"{prefix}_read_summary.png")
        feature_distribution(plt, names, counts, f"{prefix}_reads_per_feature.png")
        library_qc(plt, names, metrics, f"{prefix}_library_qc.png")
        sample_correlation(plt, names, counts, f"{prefix}_sample_correlation.png")
    return metrics
