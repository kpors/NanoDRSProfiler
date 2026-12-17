#!/usr/bin/env python3
"""
plot_modification_signature.py
==============================
The 3-panel modification-signature figure of one position, one PNG per position, collected in
results/<experiment>/figures/<test>_vs_<control>_modification_signatures.pdf. --window (default 5):
the positions shown on each side in the upper and middle panels. Shared code: signature_common.py.

Upper panel   -- Uncalled4 per-read normalised current at the position of
                 interest and the --window positions before and after it:
                 every read as a dot plus a box plot, test and control side by
                 side at each position. Above the boxes: the median of each box
                 and the two-sample KS p-value of each test-control pair. Title:
                 reads per sample at the position of interest.
Middle panel  -- Dorado's 2'-O-methyl probability of the REFERENCE base at
                 each of those positions (Am at A, Cm at C, Gm at G, Um at U),
                 per read, test and control side by side as dots + box plot;
                 n = reads with a call; above each box the number and % of reads
                 >= 0.8 (% of all primary sense reads with an aligned base at the
                 position, as in the lower panel).
Lower panel   -- every Dorado
                 modification call at the position of interest; the numbers above
                 the boxes are counted like the middle panel.

Counting, the same as the zoom plot (modkit pileup
--filter-threshold <t>): a read is called 2'-O-me at a position when its base
is the reference base and its most likely call (canonical = 1 - modification
probabilities, 2'-O-me, or another modification of that base) is 2'-O-me with
probability >= t; the %
is reads called 2'-O-me (most likely call, >= t) / ALL reads with a base at the
position (n; reads below t, with another base or without a call count as not
2'-O-me). --threshold (default 0.8) is pipeline.yaml modkit.filter_threshold.

Single sample (no --convert-control / --dorado-bam-control): the same three
panels with one box per position and no p-values (workflow.py: '- sample: <name>'
in uncalled4.comparisons -> <sample>_modification_signatures.pdf).
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as transforms
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from scipy.stats import ks_2samp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from signature_common import (  # noqa: E402
    CONTROL_COLOR, MAX_DOTS, TEST_COLOR, apply_style, dorado_panel, fmt_p,
    load_convert, lower_panel_pct, no_reads_figure, resolve_position_col, site_calls, trans_y)

# reference base -> Dorado code of its 2'-O-methyl modification
BOX_OFFSET = 0.2   # test at x - offset, control at x + offset
BOX_WIDTH = 0.32


def reference_bases(fasta, transcript, positions):
    """{1-based position: base (T as U)} for the positions inside the transcript."""
    if not fasta:
        return {}
    import pysam

    out = {}
    with pysam.FastaFile(fasta) as fa:
        length = fa.get_reference_length(transcript)
        for p in positions:
            if 1 <= p <= length:
                out[p] = fa.fetch(transcript, p - 1, p).upper().replace("T", "U")
    return out


def style_boxes(bp, colors):
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.25)
        patch.set_edgecolor(color)
    for median, color in zip(bp["medians"], colors):
        median.set_color(color)


def boxes_with_dots(ax, groups, rng, max_dots=None, dot_size=3):
    """groups: [(x, values, color)]; draws a box + jittered dots for every non-empty group."""
    filled = [(x, np.asarray(v, dtype=float), c) for x, v, c in groups if len(v)]
    if not filled:
        return
    bp = ax.boxplot([v for _, v, _ in filled], positions=[x for x, _, _ in filled], widths=BOX_WIDTH,
                    showfliers=False, patch_artist=True, manage_ticks=False)
    style_boxes(bp, [c for _, _, c in filled])
    for x, vals, color in filled:
        shown = vals
        if max_dots and len(shown) > max_dots:
            shown = rng.choice(shown, max_dots, replace=False)
        jitter = rng.normal(0, 0.035, size=len(shown))
        ax.scatter(x + jitter, shown, s=dot_size, color=color, alpha=0.35, linewidths=0, zorder=3)


def position_axis(ax, positions, bases, target):
    ax.set_xticks(positions)
    ax.set_xticklabels([f"{bases.get(p, '')}\n{p}" for p in positions], fontsize=6)
    for label, p in zip(ax.get_xticklabels(), positions):
        if p == target:
            label.set_fontweight("bold")
    ax.set_xlim(positions[0] - 0.6, positions[-1] + 0.6)
    ax.axvspan(target - 0.5, target + 0.5, color="#000000", alpha=0.05, lw=0, zorder=0)
    ax.set_xlabel("Reference base and position")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--convert-test", required=True, help="uncalled4 convert TSV for the test sample")
    ap.add_argument("--convert-control", help="uncalled4 convert TSV for the control sample; "
                                               "omit for a single-sample figure (no p-values)")
    ap.add_argument("--ref-fasta", help="reference FASTA (indexed): base letters and the 2'-O-me code per position")
    ap.add_argument("--dorado-bam-test", help="Dorado modbase BAM of the test sample (middle and lower panel)")
    ap.add_argument("--dorado-bam-control", help="Same, for the control sample")
    ap.add_argument("--transcript", required=True)
    ap.add_argument("--position", required=True, type=int, help="1-based transcript position of interest")
    ap.add_argument("--window", type=int, default=5, help="positions shown before and after the position (default 5)")
    ap.add_argument("--test-name", default="test")
    ap.add_argument("--control-name", default="control")
    ap.add_argument("--site-name", default="", help="annotation shown after the position in the figure title")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threshold", type=float, default=0.8,
                    help="call threshold, as modkit's --filter-threshold (pipeline.yaml modkit.filter_threshold): a "
                         "read counts at a position when its most likely call is at least this probable (default 0.8)")
    ap.add_argument("--skip-modbase-panel", action="store_true",
                    help="skip the Dorado panels (middle and lower), e.g. without Dorado BAMs")
    args = ap.parse_args()

    apply_style()
    single = args.convert_control is None
    args.single_sample = single           # read by dorado_panel()
    if single:
        args.dorado_bam_control = None
    conv_test = load_convert(args.convert_test)
    conv_ctrl = pd.DataFrame(columns=["pos", "read_id", "current"]) if single else load_convert(args.convert_control)
    if conv_test.empty or (conv_ctrl.empty and not single):
        no_reads_figure(args, conv_test, conv_ctrl)
        return
    pc_t = resolve_position_col(conv_test, "convert-test")
    pc_c = "pos" if single else resolve_position_col(conv_ctrl, "convert-control")
    off = 0.0 if single else BOX_OFFSET     # one box per position when there is no control

    positions = list(range(max(args.position - args.window, 1), args.position + args.window + 1))
    bases = reference_bases(args.ref_fasta, args.transcript, positions)

    fig = plt.figure(figsize=(9.0, 9.5))
    gs = GridSpec(3, 1, height_ratios=[1.2, 1.3, 1.1], hspace=0.85, figure=fig)
    site = f"Reference position {args.position}" + (f", {args.site_name}" if args.site_name else "")
    fig.suptitle(f"{args.transcript}\n{site}", fontsize=9, y=1.0)
    handles = [Patch(facecolor=TEST_COLOR, alpha=0.6, label=args.test_name)]
    if not single:
        handles.append(Patch(facecolor=CONTROL_COLOR, alpha=0.6, label=args.control_name))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=2, frameon=False, fontsize=7)
    rng = np.random.default_rng(0)

    # ------------------------------------------------------------------
    # Upper panel: per-read current at every position of the window
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0])
    cur_t = {p: conv_test.loc[conv_test[pc_t] == p, "current"].dropna().values for p in positions}
    cur_c = {p: conv_ctrl.loc[conv_ctrl[pc_c] == p, "current"].dropna().values for p in positions}
    boxes_with_dots(ax_a, [g for p in positions for g in ((p - off, cur_t[p], TEST_COLOR),
                                                           (p + off, cur_c[p], CONTROL_COLOR))],
                    rng, dot_size=2)
    row = transforms.blended_transform_factory(ax_a.transData, ax_a.transAxes)
    for p in positions:
        for dx, vals, color in ((-off, cur_t[p], TEST_COLOR), (off, cur_c[p], CONTROL_COLOR)):
            if len(vals):
                ax_a.text(p + dx, 1.02, f"{np.median(vals):.3g}", transform=row, ha="center", va="bottom",
                          fontsize=4.5, color=color)
        if len(cur_t[p]) and len(cur_c[p]):
            pval = ks_2samp(cur_t[p], cur_c[p]).pvalue
            ax_a.text(p, 1.10, fmt_p(pval), transform=row, ha="center", va="bottom", fontsize=5,
                      fontweight="bold" if pval <= 0.05 else "normal", color="#3b6ea8" if pval <= 0.05 else "#555555")
    lbl = transforms.blended_transform_factory(ax_a.transAxes, ax_a.transAxes)
    ax_a.text(-0.01, 1.02, "median", transform=lbl, ha="right", va="bottom", fontsize=5, color="#555555")
    if not single:
        ax_a.text(-0.01, 1.10, "p (KS)", transform=lbl, ha="right", va="bottom", fontsize=5, color="#555555")
    position_axis(ax_a, positions, bases, args.position)
    ax_a.set_ylabel("Normalised current")
    ax_a.set_title(f"Per-read current, positions {positions[0]}-{positions[-1]} - Uncalled4 "
                   f"(reads at {args.position}: n={len(cur_t[args.position])}"
                   + ("" if single else f" | {len(cur_c[args.position])}") + ")",
                   loc="left", pad=12 if single else 22)

    # ------------------------------------------------------------------
    # Middle panel: Dorado 2'-O-me probability of the reference base
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[1])
    have_bams = args.dorado_bam_test and (args.dorado_bam_control or single) and not args.skip_modbase_panel
    if not have_bams:
        ax_b.axis("off")
        ax_b.text(0.5, 0.5, "Dorado modbase panel skipped (no BAMs given / --skip-modbase-panel)",
                  ha="center", va="center", fontsize=8, color="grey")
    elif not bases:
        ax_b.axis("off")
        ax_b.text(0.5, 0.5, "no --ref-fasta (or transcript not in it): reference bases unknown",
                  ha="center", va="center", fontsize=8, color="grey")
    else:
        thr = args.threshold
        dor_t = site_calls(args.dorado_bam_test, args.transcript, positions, bases, thr)
        dor_c = site_calls(args.dorado_bam_control, args.transcript, positions, bases, thr) if not single else None
        pairs = lambda p: (((-off, dor_t[p], TEST_COLOR),) if single else
                           ((-off, dor_t[p], TEST_COLOR), (off, dor_c[p], CONTROL_COLOR)))
        groups = [(p + dx, d["probs"], color) for p in positions for dx, d, color in pairs(p)]
        boxes_with_dots(ax_b, groups, rng, max_dots=MAX_DOTS)
        for p in positions:
            for dx, d, color in pairs(p):
                # % = reads called 2'-O-me (most likely call, >= threshold) / all reads covering the position (n)
                pct = 100 * d["k"] / d["n_total"] if d["n_total"] else 0.0
                ax_b.text(p + dx, 1.08, f"{d['k']}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=4.5,
                          color=color)
                ax_b.text(p + dx, -0.07, f"n=\n{d['n_total']}", ha="center", va="top", fontsize=4.5,
                          color=color, linespacing=0.9)
        ax_b.set_ylim(-0.32, 1.3)
        ax_b.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax_b.axhspan(thr, 1.05, color="#3b6ea8", alpha=0.07, lw=0, zorder=0)
        ax_b.axhline(thr, color="#3b6ea8", ls="--", lw=0.8, zorder=0)
        ax_b.text(1.0, thr, f" ≥ {thr:g}", transform=trans_y(ax_b),
                  ha="left", va="center", fontsize=6, color="#3b6ea8")
        position_axis(ax_b, positions, bases, args.position)
        ax_b.set_ylabel("Dorado 2'-O-me\nprobability")
        ax_b.set_title(f"Dorado 2'-O-me probability of the reference base (Am/Cm/Gm/Um); "
                       f"% = reads called 2'-O-me (≥ {thr:g}) / reads covering the position (n)", loc="left")
        reads_at = {TEST_COLOR: (dor_t[args.position]["reads"], dor_t[args.position]["n_total"])}
        if not single:
            reads_at[CONTROL_COLOR] = (dor_c[args.position]["reads"], dor_c[args.position]["n_total"])
        args.lower_pct = (lower_panel_pct(None, thr), reads_at)

    # ------------------------------------------------------------------
    # Lower panel: unchanged from v1
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[2])
    dorado_panel(ax_c, args, threshold_label=False, threshold=args.threshold,
                 counted=getattr(args, "lower_pct", None))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, bbox_inches="tight")
    print(f"[plot_modification_signature_v2] wrote {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
