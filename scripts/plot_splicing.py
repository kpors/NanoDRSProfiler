#!/usr/bin/env python3
"""Draw the splicing figures of one isoform target from the tables of splice_tables.py.

  <target>_isoforms.pdf   isoform structures | % of reads per sample | poly(A) length per sample
                          (copied to results as <target>_isoforms_polya_len.pdf)
  <target>_sashimi.pdf    coverage and junction arcs per sample, isoform structures underneath
"""
import argparse
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import PathPatch, Rectangle  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from matplotlib.ticker import MultipleLocator  # noqa: E402

# categorical slots in fixed order (condition identity), sequential blue ramp (magnitude)
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]   # second cue next to colour when there are many conditions
BLUES = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e0"
EXON, INTRON = "#3d3d3a", "#8a8984"

plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "axes.edgecolor": MUTED,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none",
})


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--construct", required=True)
    p.add_argument("--tables-dir", required=True)
    p.add_argument("--sample", nargs=2, action="append", required=True, metavar=("NAME", "CONDITION"),
                   help="samples in plotting order")
    p.add_argument("--outdir", required=True)
    p.add_argument("--formats", nargs="+", default=["pdf"])
    p.add_argument("--max-isoforms", type=int, default=12)
    p.add_argument("--min-isoform-reads", type=int, default=5)
    p.add_argument("--min-junction-reads", type=int, default=5)
    return p.parse_args()


def ranges(text):
    if not isinstance(text, str) or text in (".", ""):
        return []
    return [tuple(int(x) for x in r.split("-")) for r in text.split(",")]


def short_id(tid):
    # IsoQuant's novel ids look like transcript3.<construct>.nnic; without an annotation every
    # isoform is "nnic" (novel not in catalog), so only the first part is informative.
    # With an annotation (--genedb) known transcripts keep their reference ids (e.g. ENST00000381652.4, or the transgene GTF's ids), shown in full.
    m = re.match(r"^(transcript\d+)\.", str(tid))
    return m.group(1) if m else str(tid)


def sample_style(samples):
    """One colour (and marker shape, as a second cue) per sample, shared by all per-sample plots."""
    colour = {name: SLOTS[i % len(SLOTS)] for i, (name, _) in enumerate(samples)}
    marker = {name: MARKERS[(i + i // len(SLOTS)) % len(MARKERS)] for i, (name, _) in enumerate(samples)}
    return colour, marker


def save(fig, outdir, name, formats):
    for fmt in formats:
        fig.savefig(os.path.join(outdir, f"{name}.{fmt}"), dpi=300 if fmt == "png" else None, bbox_inches="tight")
    plt.close(fig)


def figure_title(fig, text):
    fig.suptitle(text, x=0.125, y=1 + 0.35 / fig.get_figheight(), ha="left", fontsize=10, color=INK)


def style(ax, left=False):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if not left:
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)


def draw_structure(ax, y, exons, junction_labels=None, height=0.42):
    if not exons:
        return
    ax.plot([exons[0][0], exons[-1][1]], [y, y], color=INTRON, lw=0.8, solid_capstyle="butt", zorder=1)
    for s, e in exons:
        ax.add_patch(Rectangle((s - 0.5, y - height / 2), e - s + 1, height, facecolor=EXON, edgecolor="none",
                               zorder=2))
    if junction_labels:
        for (a, b), label in zip(zip(exons, exons[1:]), junction_labels):
            ax.text((a[1] + b[0]) / 2, y + height / 2 + 0.04, label, ha="center", va="bottom", fontsize=6,
                    color=INK2)


def hboxplot(ax, vals, pos, width):
    kw = dict(positions=[pos], widths=width, showfliers=False, patch_artist=True, manage_ticks=False)
    try:
        return ax.boxplot(vals, orientation="horizontal", **kw)   # matplotlib >= 3.10
    except TypeError:
        return ax.boxplot(vals, vert=False, **kw)


def plot_region(reads, isoforms):
    starts = list(reads["start"]) + [r[0][0] for r in isoforms]
    ends = list(reads["end"]) + [r[-1][1] for r in isoforms]
    if not starts:
        return 0, 1
    lo, hi = np.percentile(starts, 0.5), np.percentile(ends, 99.5)
    pad = max(20, 0.03 * (hi - lo))
    return lo - pad, hi + pad


def isoform_figure(c, iso, reads, samples, colors, args):
    shown = iso.groupby("isoform_id")["n_reads"].max()
    keep = shown[shown >= args.min_isoform_reads].index
    order = (iso[iso["isoform_id"].isin(keep)].groupby("isoform_id")["total_reads_all_samples"].first()
             .sort_values(ascending=False).index[:args.max_isoforms].tolist())
    rest = [i for i in iso["isoform_id"].unique() if i not in order]
    meta = iso.drop_duplicates("isoform_id").set_index("isoform_id")
    rows = order + (["other"] if rest else [])
    n = max(len(rows), 1)

    names = [s for s, _ in samples]
    frac = iso.pivot_table(index="isoform_id", columns="sample", values="fraction", aggfunc="first").reindex(
        columns=names)
    mat = np.full((n, len(names)), np.nan)
    for i, tid in enumerate(rows):
        if tid == "other":
            mat[i] = frac.reindex(rest).sum(min_count=1).values if rest else np.nan
        elif tid in frac.index:
            mat[i] = frac.loc[tid].values

    row_height = max(0.42, 0.09 * len(samples))
    fig = plt.figure(figsize=(11, 1.2 + row_height * n))
    gs = fig.add_gridspec(1, 3, width_ratios=[5, 0.5 * len(names) + 0.6, 2.6], wspace=0.08)
    ax_s, ax_h, ax_p = (fig.add_subplot(gs[0, i]) for i in range(3))

    # structures
    exons_by_row = [ranges(meta.loc[t, "exons"]) if t != "other" else [] for t in rows]
    lo, hi = plot_region(reads, [e for e in exons_by_row if e])
    for i, (tid, exons) in enumerate(zip(rows, exons_by_row)):
        y = n - 1 - i
        if tid == "other":
            ax_s.text(lo, y, f"{len(rest)} other isoforms", va="center", color=MUTED, fontsize=7)
            continue
        chain = meta.loc[tid, "junction_chain"]
        draw_structure(ax_s, y, exons, chain.split("+") if chain != "unspliced" else None)
    ax_s.set_xlim(lo, hi)
    ax_s.set_ylim(-0.6, n + 0.4)
    ax_s.set_yticks(range(n))
    ax_s.set_yticklabels([short_id(t) if t != "other" else "" for t in rows][::-1], fontsize=7)
    ax_s.set_xlabel(f"position on {c} (nt)")
    ax_s.set_title("IsoQuant isoforms", loc="left", color=INK)
    style(ax_s)

    # usage heatmap
    cmap = LinearSegmentedColormap.from_list("seq", BLUES)
    cmap.set_bad("#f0efec")   # sample without reads
    ax_h.imshow(np.ma.masked_invalid(mat) * 100, aspect="auto", cmap=cmap, vmin=0, vmax=100,
                extent=(-0.5, len(names) - 0.5, -0.5, n - 0.5), origin="upper")
    for i in range(n):
        for j in range(len(names)):
            v = mat[i, j]
            label = "–" if np.isnan(v) else f"{v * 100:.0f}"
            ax_h.text(j, n - 1 - i, label, ha="center", va="center", fontsize=6.5,
                      color="white" if not np.isnan(v) and v > 0.45 else INK)
    for j in range(len(names) + 1):
        ax_h.axvline(j - 0.5, color="white", lw=2)
    for i in range(n + 1):
        ax_h.axhline(i - 0.5, color="white", lw=2)
    unique_reads = reads[reads["isoquant_assignment"].isin(["unique", "unique_minor_difference"])]
    n_unique = unique_reads.groupby("sample").size()
    ax_h.set_xticks(range(len(names)))
    upright = max(len(x) for x in names) <= 8
    ax_h.set_xticklabels([f"{x}\nn={int(n_unique.get(x, 0))}" for x in names], fontsize=7,
                         rotation=0 if upright else 45, ha="center" if upright else "right")
    # condition strip above the columns
    for j, (_, cond) in enumerate(samples):
        ax_h.add_patch(Rectangle((j - 0.5, n - 0.5 + 0.12), 1, 0.22, facecolor="#c9c8c1", edgecolor="white",
                                 lw=2, clip_on=False))
    for cond in dict.fromkeys(cond for _, cond in samples):
        cols = [j for j, (_, c_) in enumerate(samples) if c_ == cond]
        ax_h.text(np.mean(cols), n - 0.5 + 0.42, cond, ha="center", va="bottom", fontsize=7, color=INK)
    ax_h.set_ylim(-0.6, n + 0.4)
    ax_h.set_yticks([])
    ax_h.set_title("% of uniquely assigned reads", loc="left", color=INK, fontsize=8)
    for side in ax_h.spines.values():
        side.set_visible(False)
    ax_h.tick_params(length=0)

    # poly(A) per isoform and sample
    colour, _ = sample_style(samples)
    unique = reads[reads["isoquant_assignment"].isin(["unique", "unique_minor_difference"])]
    has_polya = unique["polyA_length"].notna().any()
    width = 0.7 / max(len(samples), 1)
    for i, tid in enumerate(rows):
        y = n - 1 - i
        sub = unique[unique["isoquant_isoform"].isin(rest if tid == "other" else [tid])]
        for k, (name, _) in enumerate(samples):
            vals = sub.loc[sub["sample"] == name, "polyA_length"].dropna().values
            if len(vals) < 3:
                continue
            pos = y + 0.35 - width * (k + 0.5)
            bp = hboxplot(ax_p, vals, pos, width * 0.8)
            for box in bp["boxes"]:
                box.set(facecolor=colour[name], edgecolor=colour[name], alpha=0.85, linewidth=0.6)
            for part in ("whiskers", "caps"):
                for line in bp[part]:
                    line.set(color=colour[name], linewidth=0.8)
            for line in bp["medians"]:
                line.set(color="white", linewidth=1.2)
    ax_p.set_ylim(-0.6, n + 0.4)
    ax_p.set_yticks([])
    ax_p.set_xlabel("poly(A) length (nt)")
    ax_p.set_xlim(left=0)
    ax_p.xaxis.set_major_locator(MultipleLocator(100))
    ax_p.xaxis.set_minor_locator(MultipleLocator(50))
    ax_p.set_title("poly(A) length" if has_polya else "no poly(A) lengths in the reads", loc="left",
                   color=INK, fontsize=8)
    ax_p.grid(axis="x", color=GRID, lw=0.6)
    ax_p.set_axisbelow(True)
    style(ax_p)
    handles = [Rectangle((0, 0), 1, 1, facecolor=colour[name]) for name, _ in samples]
    ax_p.legend(handles, [name for name, _ in samples], frameon=False, fontsize=7, loc="upper left",
                bbox_to_anchor=(1.0, 1.0))
    figure_title(fig, f"{c}: splice isoforms")
    save(fig, args.outdir, f"{c}_isoforms", args.formats)
    return rows, exons_by_row, meta, (lo, hi)


def coverage(reads, lo, hi):
    lo, hi = int(lo), int(hi) + 1
    diff = np.zeros(hi - lo + 2)
    for text in reads["exons"]:
        for s, e in ranges(text):
            s, e = max(s, lo), min(e, hi - 1)
            if e >= s:
                diff[s - lo] += 1
                diff[e - lo + 1] -= 1
    return np.arange(lo, hi), np.cumsum(diff)[:hi - lo]


def arc(ax, s, e, height, base, color, lw):
    verts = [(s, base), (s, base + height), (e, base + height), (e, base)]
    path = Path(verts, [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    ax.add_patch(PathPatch(path, facecolor="none", edgecolor=color, lw=lw, alpha=0.9))


def sashimi_figure(c, reads, junctions, samples, colors, rows, exons_by_row, meta, region, args):
    lo, hi = region
    struct_rows = [(t, e) for t, e in zip(rows, exons_by_row) if e][:6]
    n = len(samples)
    fig, axes = plt.subplots(n + 1, 1, figsize=(10, 1.15 * n + 0.35 * len(struct_rows) + 0.8), sharex=True,
                             gridspec_kw={"height_ratios": [1] * n + [0.3 * max(len(struct_rows), 1)],
                                          "hspace": 0.25})
    for ax, (name, cond) in zip(axes, samples):
        sub = reads[reads["sample"] == name]
        x, cov = coverage(sub, lo, hi)
        ymax = max(cov.max() if len(cov) else 0, 1)
        ax.fill_between(x, cov, step="mid", color=colors[cond], alpha=0.35, lw=0)
        ax.plot(x, cov, drawstyle="steps-mid", color=colors[cond], lw=0.8)
        js = junctions[(junctions["sample"] == name) & (junctions["n_spliced"] >= args.min_junction_reads)]
        top = js["n_spliced"].max() if len(js) else 1
        for k, j in enumerate(js.sort_values(["start", "end"]).itertuples()):
            # alternate arcs above the coverage and below the axis so nested junctions stay readable
            sign = 1 if k % 2 == 0 else -1
            h = sign * ymax * (0.3 + 0.45 * j.n_spliced / top)
            base = ymax * 1.03 if sign > 0 else -ymax * 0.03
            arc(ax, j.start, j.end, h, base, INK2, 0.6 + 2.0 * j.n_spliced / top)
            ax.text((j.start + j.end) / 2, base + h * 0.75, f"{j.junction_id}: {j.n_spliced}", ha="center",
                    va="center", fontsize=6, color=INK, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))
        ax.set_ylim(-ymax * 0.85, ymax * 1.85)
        ax.set_yticks([0, int(ymax)])
        ax.set_ylabel(f"{name}\n({len(sub)} reads)", rotation=0, ha="right", va="center", fontsize=7, color=INK)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.axhline(0, color=MUTED, lw=0.6)
        ax.set_axisbelow(True)
        style(ax, left=True)
        ax.spines["bottom"].set_visible(False)
        ax.spines["left"].set_bounds(0, ymax)
        ax.tick_params(axis="x", length=0)
    conditions = list(dict.fromkeys(cond for _, cond in samples))
    handles = [Rectangle((0, 0), 1, 1, facecolor=colors[c_], alpha=0.6) for c_ in conditions]
    axes[0].legend(handles, conditions, frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax = axes[-1]
    for i, (tid, exons) in enumerate(struct_rows):
        y = len(struct_rows) - 1 - i
        draw_structure(ax, y, exons, height=0.5)
        ax.text(lo, y, f"{short_id(tid)}  {meta.loc[tid, 'junction_chain']}  ", ha="right", va="center",
                fontsize=6.5, color=INK2)
    ax.set_ylim(-0.6, max(len(struct_rows), 1) - 0.4)
    ax.set_yticks([])
    style(ax)
    ax.set_xlim(lo, hi)
    ax.set_xlabel(f"position on {c} (nt)")
    axes[0].set_title(f"{c}: coverage and junction reads per sample (arcs: junctions with ≥{args.min_junction_reads} "
                      f"reads)", loc="left", color=INK)
    save(fig, args.outdir, f"{c}_sashimi", args.formats)


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    c = args.construct
    samples = [tuple(s) for s in args.sample]
    conditions = list(dict.fromkeys(cond for _, cond in samples))
    colors = {cond: SLOTS[i] if i < len(SLOTS) else MUTED for i, cond in enumerate(conditions)}

    t = args.tables_dir
    iso = pd.read_csv(os.path.join(t, f"{c}_isoforms.tsv"), sep="\t")
    reads = pd.read_csv(os.path.join(t, f"{c}_reads.tsv.gz"), sep="\t")
    junctions = pd.read_csv(os.path.join(t, f"{c}_junctions.tsv"), sep="\t")

    if reads.empty:
        for name in ("isoforms", "sashimi"):
            fig, ax = plt.subplots(figsize=(6, 1.5))
            ax.text(0.5, 0.5, f"{c}: no reads passed the read selection", ha="center", va="center")
            ax.axis("off")
            save(fig, args.outdir, f"{c}_{name}", args.formats)
        return
    if iso.empty:
        # reads, but IsoQuant built no isoform models: say so instead of drawing (and crashing on) none
        fig, ax = plt.subplots(figsize=(6, 1.5))
        ax.text(0.5, 0.5, f"{c}: no isoform models (IsoQuant found none in {len(reads)} reads)",
                ha="center", va="center")
        ax.axis("off")
        save(fig, args.outdir, f"{c}_isoforms", args.formats)
        rows, exons_by_row, meta, region = [], [], iso.set_index("isoform_id"), plot_region(reads, [])
    else:
        rows, exons_by_row, meta, region = isoform_figure(c, iso, reads, samples, colors, args)
    sashimi_figure(c, reads, junctions, samples, colors, rows, exons_by_row, meta, region, args)


if __name__ == "__main__":
    main()
