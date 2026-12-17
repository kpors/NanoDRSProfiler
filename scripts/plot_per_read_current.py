#!/usr/bin/env python3
"""
plot_per_read_current.py
========================
One PDF per experiment, one page per position: per-read normalised current
(Uncalled4 dtw.current) at exactly that position for every sample, as a
strip+box plot. Each compared sample gets the two-sample KS test against the
sample it is compared with in experiments.yaml (uncalled4.comparisons),
written above its box.

    python plot_per_read_current.py \
        --sample wt --sample d86 ... \
        --ks d86=wt --ks d71=wt ... \
        --positions-json positions.json --out exp_01_per_read_current.pdf

--sample order is the plotting order (left to right). positions.json is
[{"transcript": ..., "position": 1985, "name": "...",
  "convert": {"<sample>": "<convert tsv for that transcript>"}}, ...].
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from signature_common import (  # noqa: E402
    CONTROL_COLOR,
    TEST_COLOR,
    annotate_outside_whiskers,
    fmt_p,
    apply_style,
    load_convert,
    resolve_position_col,
)

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import ks_2samp  # noqa: E402

# first two samples keep the orange / grey of the signature plots
PALETTE = [TEST_COLOR, CONTROL_COLOR, "#2f6db5", "#3a9a5b", "#8e5bb5", "#c9a227", "#1aa3a3", "#b5487a"]


def sample_colors(samples):
    palette = PALETTE
    return {s: palette[i % len(palette)] for i, s in enumerate(samples)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", action="append", required=True, metavar="NAME",
                    help="sample name, in plotting order (repeat)")
    ap.add_argument("--ks", action="append", default=[], metavar="SAMPLE=REFERENCE",
                    help="KS test of SAMPLE against REFERENCE, shown above SAMPLE's box (repeat)")
    ap.add_argument("--positions-json", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    apply_style()
    samples = args.sample
    colors = sample_colors(samples)
    ks_ref = dict(pair.split("=", 1) for pair in args.ks)
    with open(args.positions_json) as fh:
        sites = json.load(fh)

    cache = {}

    def at_position(path, position):
        if path not in cache:
            df = load_convert(path)
            cache[path] = (df, resolve_position_col(df, path))
        df, pos_col = cache[path]
        return df.loc[df[pos_col] == position, "current"].dropna().values

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with PdfPages(args.out) as pdf:
        for site in sites:
            transcript, position, name = site["transcript"], int(site["position"]), site.get("name", "")
            # a sample whose reference does not hold this transcript has no convert table: no reads
            values = {s: at_position(site["convert"][s], position) if s in site["convert"] else np.array([])
                      for s in samples}

            fig, ax = plt.subplots(figsize=(max(4.5, 1.1 * len(samples) + 1.5), 4.2))
            label = f"Reference position {position}" + (f", {name}" if name else "")
            fig.suptitle(f"{transcript}\n{label}", fontsize=9, y=1.02)
            fig.legend(handles=[Patch(facecolor=colors[s], alpha=0.6, label=s) for s in samples],
                       loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=min(len(samples), 2),
                       frameon=False, fontsize=6.5)

            xs = [i for i, s in enumerate(samples) if len(values[s])]
            if xs:
                data = [values[samples[i]] for i in xs]
                bp = ax.boxplot(data, positions=xs, widths=0.45, showfliers=False, patch_artist=True)
                for patch, med, i in zip(bp["boxes"], bp["medians"], xs):
                    c = colors[samples[i]]
                    patch.set_facecolor(c)
                    patch.set_alpha(0.25)
                    patch.set_edgecolor(c)
                    med.set_color(c)
                annotate_outside_whiskers(ax, bp, data, xs, [colors[samples[i]] for i in xs], 0.45)
                rng = np.random.default_rng(0)
                for i, vals in zip(xs, data):
                    shown = vals if len(vals) <= 300 else rng.choice(vals, 300, replace=False)
                    ax.scatter(i + rng.normal(0, 0.06, len(shown)), shown, s=5,
                               color=colors[samples[i]], alpha=0.45, linewidths=0)

                # KS p-value above each compared sample, against its reference
                ymax = max(np.max(v) for v in data)
                ymin = min(np.min(v) for v in data)
                pad = 0.06 * (ymax - ymin if ymax > ymin else 1)
                for i, s in enumerate(samples):
                    ref = ks_ref.get(s)
                    if ref and len(values[s]) and len(values.get(ref, [])):
                        stat, p = ks_2samp(values[s], values[ref])
                        ax.text(i, ymax + pad, f"KS={stat:.2f}\np={fmt_p(p)}", ha="center", va="bottom",
                                fontsize=6, color=colors[s])
                ax.set_ylim(ymin - pad, ymax + 4 * pad)
            else:
                ax.text(0.5, 0.5, "no reads with coverage at this position", transform=ax.transAxes,
                        ha="center", va="center", fontsize=8, color="grey")

            ax.set_xticks(range(len(samples)))
            ax.set_xticklabels([f"n={len(values[s])}" if s in site["convert"] else "not in\nreference"
                                for s in samples])
            for tick, s in zip(ax.get_xticklabels(), samples):
                tick.set_color(colors[s])
            ax.set_xlim(-0.6, len(samples) - 0.4)
            ax.set_ylabel("Normalised current")
            ax.set_title(f"Per-read current at position {position} - Uncalled4", loc="left", fontsize=8)
            refs = sorted(set(ks_ref.values()))
            if refs:
                fig.text(0.5, -0.07 - 0.035 * ((len(samples) + 1) // 2), f"KS test of each sample vs {', '.join(refs)}",
                         ha="center", va="top", fontsize=6, color="#555555")

            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)
            print(f"[plot_per_read_current] {transcript}:{position} " +
                  ", ".join(f"{s} n={len(values[s])}" for s in samples), file=sys.stderr)
    print(f"[plot_per_read_current] wrote {args.out} ({len(sites)} pages)", file=sys.stderr)


if __name__ == "__main__":
    main()
