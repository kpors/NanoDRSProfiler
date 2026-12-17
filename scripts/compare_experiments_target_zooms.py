"""Coverage and modification figure of one experiment (gwf ZoomPlot_<transcript> targets).

One landscape page per assay (m6A, 2'-O-methylation) and transcript in --targets-json, with the
samples that carry the transcript overlaid: the whole transcript, its coverage, and one zoom panel
per position of interest (+/- --zoom-window positions), each labelled with its reference base.

Input: modkit pileups named <experiment>_<sample>_merged_filtered_pileup_<m6a|2o>.bed[.gz].
Only + strand rows, and with --ref SAMPLE=FASTA only the modification code of the reference base
(a/Am at A, Cm at C, Gm at G, Um at U/T); rows of reads with another base there are dropped (count
printed per sample and assay).
Percentage: N_mod / (N_valid_cov + N_fail + N_diff + N_nocall), i.e. reads called modified out of all
reads with a base at the position; the coverage panel and --min-coverage use the same read count.
--site-filter common keeps sites with coverage >= --min-coverage in all samples, independent filters
each sample on its own. A transcript without pileup rows gets a "no modkit rows" page.
"""

import argparse
import json
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import pandas as pd


COLUMNS = ["transcript", "start", "end", "mod_code", "score", "strand",
           "thick_start", "thick_end", "color", "valid_cov", "pct_mod",
           "n_mod", "n_canonical", "n_other_mod", "n_delete", "n_fail",
           "n_diff", "n_nocall"]
CODES = {"m6a": {"a"}, "2o": {"69426", "19228", "19229", "19227"}}
LABELS = {"m6a": "m6A", "2o": "2'-O-methylation (Am / Cm / Gm / Um)"}
REF_SEQS = {}       # {sample: {transcript: sequence}}, filled by read_data() when --ref is given
CODE_BASE = {"a": "A", "69426": "A", "19228": "C", "19229": "G", "19227": "U"}
SUFFIX = re.compile(r"_merged_filtered_pileup_(m6a|2o)\.bed(?:\.gz)?$", re.I)


def read_targets(path):
    """{transcript: sorted 1-based positions} from the pipeline's targets JSON. A transcript's value is
    its list of positions, or (when not every sample carries the transcript)
    {"positions": [...], "samples": [the samples whose reference holds it]}."""
    raw = json.loads(Path(path).read_text())
    targets = {}
    for transcript, positions in raw.items():
        if isinstance(positions, dict):
            positions = positions.get("positions")
        positions = sorted({int(p) for p in (positions or [])})
        if any(p < 1 for p in positions):
            raise ValueError(f"Positions must be 1-based (>= 1): {transcript}")
        targets[str(transcript)] = positions
    return targets


def read_carriers(path):
    """{transcript: [samples]} for the transcripts the targets JSON gives samples for; a
    transcript without them is in every sample's reference."""
    raw = json.loads(Path(path).read_text())
    return {str(t): list(v["samples"]) for t, v in raw.items() if isinstance(v, dict) and v.get("samples")}


def read_fasta_indexed(path, names):
    """{name: sequence (upper case, T as U)} for the wanted names, read through the FASTA's .fai."""
    fai = Path(str(path) + ".fai")
    if not fai.exists():
        raise ValueError(f"Reference {path} has no index {fai} (samtools faidx {path})")
    index = {}
    for line in fai.read_text().splitlines():
        f = line.split("\t")
        if f[0] in names:
            index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    seqs = {}
    with open(path, "rb") as fh:
        for name, (length, offset, line_bases, line_width) in index.items():
            n_lines = (length - 1) // line_bases + 1 if length else 0
            fh.seek(offset)
            raw = fh.read(n_lines * line_width).decode("ascii", "replace")
            seqs[name] = "".join(raw.split())[:length].upper().replace("T", "U")
    return seqs


def keep_reference_base(df, seqs, label):
    """Rows whose modification code belongs to the reference base at that position (others: reads with
    another base there). Prints how many rows were dropped."""
    def ref_base(row):
        seq = seqs.get(row.transcript)
        return seq[row.start] if seq is not None and 0 <= row.start < len(seq) else ""
    if df.empty:
        return df
    bases = df.apply(ref_base, axis=1)
    missing = sorted(set(df.transcript[bases == ""]))
    if missing:
        raise ValueError(f"{label}: transcript(s) {missing[:5]} not in the sample's reference (or position past its end)")
    keep = df.mod_code.map(CODE_BASE) == bases
    dropped = int((~keep).sum())
    if dropped:
        print(f"{label}: dropped {dropped} row(s) whose modification code does not match the reference base",
              flush=True)
    return df[keep].copy()


def read_data(bed_files, experiment, keep_transcripts=(), refs=None):
    groups = {}
    sources = []
    prefix = f"{experiment}_"
    for path in sorted(Path(p) for p in bed_files):
        match = SUFFIX.search(path.name)
        if not match or not path.name.startswith(prefix):
            raise ValueError(f"Unrecognized bedMethyl filename: {path}")
        sample = path.name[len(prefix):match.start()]
        assay = match.group(1).lower()
        key = experiment, assay
        if sample in groups.get(key, {}):
            raise ValueError(f"Duplicate input for {experiment}/{assay}/{sample}")
        df = pd.read_csv(path, sep=r"\s+", header=None, comment="#",
                         dtype={0: str, 3: str})
        if len(df.columns) != len(COLUMNS):
            raise ValueError(f"Expected 18 bedMethyl columns: {path}")
        df.columns = COLUMNS
        df = df[(df.strand == "+") & df.mod_code.isin(CODES[assay]) &
                df.transcript.isin(list(keep_transcripts))].copy()
        for col in ("start", "end", "valid_cov", "pct_mod"):
            df[col] = pd.to_numeric(df[col], errors="raise")
        if refs is not None:
            if sample not in refs:
                raise ValueError(f"No --ref given for sample {sample} ({path})")
            df["start"] = df.start.astype(int)
            # only the transcripts in this BED: the reference may be a whole transcriptome
            seqs = REF_SEQS.setdefault(sample, {})
            seqs.update(read_fasta_indexed(refs[sample], set(df.transcript) - set(seqs)))
            df = keep_reference_base(df, seqs, f"{sample} {assay}")
        if (df[["start", "end", "valid_cov", "pct_mod"]].isna().any().any()
                or (df.start < 0).any() or (df.end != df.start + 1).any()
                or (df.start % 1 != 0).any() or (df.valid_cov < 0).any()
                or (~df.pct_mod.between(0, 100)).any()):
            raise ValueError(f"Invalid coordinates, coverage or percentage: {path}")
        if df.duplicated(["transcript", "start", "strand"]).any():
            raise ValueError(f"Multiple modification rows at a transcript position/strand: {path}")
        # % of ALL reads covering the position: modkit's pct_mod divides by its valid coverage
        # (calls >= --filter-threshold); here the denominator also holds the failed calls, reads with
        # another base and reads without a call (not deletions), as signature_v2's middle panel
        for col in ("n_mod", "n_fail", "n_diff", "n_nocall"):
            df[col] = pd.to_numeric(df[col], errors="raise")
        df["valid_cov"] = df.valid_cov + df.n_fail + df.n_diff + df.n_nocall
        df["pct_mod"] = (100 * df.n_mod / df.valid_cov.where(df.valid_cov > 0)).fillna(0.0)
        df["position"] = df.start.astype(int) + 1
        df["sample"] = sample
        groups.setdefault(key, {})[sample] = df
        sources.append(str(path.resolve()))
    if not groups:
        raise ValueError("No bedMethyl files given")
    return groups, sources


def filter_sites(data, samples, minimum, mode):
    passed = data[data.valid_cov >= minimum].copy()
    if mode == "common":
        keys = ["position", "strand", "mod_code"]
        counts = passed.groupby(keys)["sample"].nunique()
        common = counts[counts == len(samples)].reset_index()[keys]
        passed = passed.merge(common, on=keys, how="inner")
    return passed


def style_axis(ax, percentage=True, assay="m6a"):
    ax.set_xlabel("Transcript position (1-based)")
    mod_label = "m6A" if assay == "m6a" else "2'-Ome"
    ax.set_ylabel(f"{mod_label} (%)" if percentage else "Coverage (reads)")
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=7, integer=True))
    ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
    ax.ticklabel_format(axis="x", style="plain")
    if percentage:
        ax.set_ylim(-2, 102)
    else:
        ax.set_ylim(bottom=0)


def plot_page(experiment, assay, transcript, raw, samples, targets, settings, page, seq=None):
    data = filter_sites(raw, samples, settings.min_coverage, settings.site_filter)
    fig = plt.figure(figsize=(11.69, 8.27), facecolor="white")
    # room under each row for x tick labels rotated by 90 degrees (5-6 digit positions)
    grid = fig.add_gridspec(3, 3, left=0.075, right=0.98, bottom=0.135,
                            top=0.835, hspace=1.05, wspace=0.32,
                            height_ratios=[1.1, 1, 0.9])
    top = fig.add_subplot(grid[0, :])
    zoom_grid = grid[1, :].subgridspec(1, max(1, len(targets)), wspace=0.32)
    zooms = [fig.add_subplot(zoom_grid[0, i]) for i in range(len(targets))]
    if not targets:
        empty = fig.add_subplot(zoom_grid[0, 0])
        empty.axis("off")
        empty.text(0.5, 0.5, "No positions for this transcript in mod_transcript_positions",
                   transform=empty.transAxes, ha="center", color="#666666")
    coverage = fig.add_subplot(grid[2, :])
    fig.suptitle(f"{experiment} | {LABELS[assay]}\n{transcript}",
                 fontsize=13, fontweight="bold", y=0.977)
    colors = {s: plt.get_cmap("tab10")(i % 10) for i, s in enumerate(samples)}
    fig.legend(handles=[Line2D([], [], color=colors[s], marker="o", markersize=4,
                               linewidth=1, label=s) for s in samples],
               loc="upper center", bbox_to_anchor=(0.53, 0.909),
               ncol=min(len(samples), 5), frameon=False)
    top.set_title("Full transcript - modification percentage", loc="left")
    coverage.set_title("Full transcript - coverage (reads with a base at the position)", loc="left")
    for ax in [top, *zooms]:
        style_axis(ax, assay=assay)
    style_axis(coverage, percentage=False)
    # zoom dots: samples side by side, close to the position's tick (total spread <= 0.36 nt)
    spread = min(0.36, 0.24 * (len(samples) - 1))
    offsets = {sample: (0 if len(samples) == 1 else -spread / 2 + spread * i / (len(samples) - 1))
               for i, sample in enumerate(samples)}
    for sample in samples:
        tmp = data[data["sample"] == sample].sort_values("position")
        cov = raw[raw["sample"] == sample].sort_values("position")
        top.scatter(tmp.position, tmp.pct_mod, s=7, alpha=0.65,
                    color=colors[sample], marker="o", linewidths=0.5)
        coverage.plot(cov.position, cov.valid_cov, color=colors[sample],
                      linewidth=0.7, alpha=0.85)
        for ax, center in zip(zooms, targets):
            local = tmp[tmp.position.between(center - settings.window, center + settings.window)]
            ax.scatter(local.position + offsets[sample], local.pct_mod,
                       s=12, alpha=0.8, color=colors[sample], marker="o", linewidths=0.5)
    full_end = max(int(raw.position.max()), max(targets, default=1) + settings.window)
    top.set_xlim(1, full_end)
    coverage.set_xlim(1, full_end)
    coverage.set_ylim(0, max(1, float(raw.valid_cov.max()) * 1.05))
    step = 200
    while full_end // step > 80:       # at most ~80 ticks on long transcripts
        step *= 2
    if full_end // step < 5:           # short transcripts: the largest 1/2/5 x 10^k step giving >= 5 ticks
        step = max([s for k in range(4) for s in (10 ** k, 2 * 10 ** k, 5 * 10 ** k)
                    if full_end // s >= 5] or [1])
    for ax in (top, coverage):
        ax.set_xticks(list(range(step, full_end + 1, step)))
        ax.tick_params(axis="x", labelrotation=90, labelsize=7)
    for ax, center in zip(zooms, targets):
        ax.set_title(f"position {center}", loc="left")
        left, right = max(1, center - settings.window), center + settings.window
        ax.set_xlim(left - 0.5, right + 0.5)
        # a labelled tick at every position while the rotated labels fit side by side; with many
        # (narrow) zoom panels every step-th position, always including the target position
        fig_w_pt = fig.get_figwidth() * 72
        width_pt = ax.get_position().width * fig_w_pt
        fits = max(2, int(width_pt // (6 * 1.6)))         # rotated 6 pt labels need ~1.6 x their size
        step = max(1, math.ceil((right - left + 1) / fits))
        major = sorted({p for p in range(left, right + 1) if (p - center) % step == 0})
        ax.set_xticks(major)
        if seq:
            # reference base before the position (rotated label reads "A 300")
            ax.set_xticklabels([f"{seq[p - 1]} {p}" if p <= len(seq) else str(p) for p in major])
        ax.set_xticks(list(range(left, right + 1)), minor=True)
        ax.tick_params(axis="x", labelrotation=90, labelsize=6)
        ax.grid(axis="x", which="both", color="#eeeeee", linewidth=0.45)
        ax.axvline(center, color="#555555", linestyle="--", linewidth=0.8, zorder=0)
        top.axvline(center, color="#777777", linestyle="--", linewidth=0.7, zorder=0)
        top.text(center, 99, str(center), rotation=90, va="top", ha="right", fontsize=6)
        in_window = data[data.position.between(center - settings.window, center + settings.window)]
        if in_window.empty:
            ax.text(0.5, 0.5, "No sites pass filter", transform=ax.transAxes, ha="center", color="#666666")
        # y zoomed per panel: 0 to the next 10% step at or above the panel's highest value
        ymax = min(100, max(10, 10 * math.ceil(in_window.pct_mod.max() / 10))) if not in_window.empty else 100
        ax.set_ylim(-0.02 * ymax, ymax * 1.02)
        if ax is not zooms[0]:
            ax.set_ylabel("")
        ax.set_xlabel("")
    if zooms:
        # row heading, in the style of the full-transcript panel titles
        mod = "m6A" if assay == "m6a" else "2'-O-me"
        fig.text(zooms[0].get_position().x0, zooms[0].get_position().y1 + 0.045,
                 f"Zoom - {mod} % of the reference base, ±{settings.window} nt around each position",
                 ha="left", va="bottom", fontsize=plt.rcParams["axes.titlesize"])
        # one x-axis title, centred under the row of zoom panels, below their rotated tick labels
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        inv = fig.transFigure.inverted()
        lowest = min([inv.transform((0, lab.get_window_extent(renderer).y0))[1]
                      for ax in zooms for lab in ax.get_xticklabels() if lab.get_text()]
                     or [zooms[0].get_position().y0 - 0.03])
        x0, x1 = zooms[0].get_position().x0, zooms[-1].get_position().x1
        fig.text((x0 + x1) / 2, lowest - 0.008, "Transcript position (1-based)",
                 ha="center", va="top", fontsize=plt.rcParams["axes.labelsize"])
    if data.empty:
        top.text(0.5, 0.5, "No modification sites pass filter", transform=top.transAxes, ha="center")
    policy = "every available sample" if settings.site_filter == "common" else "each sample independently"
    fig.text(0.075, 0.026, "Zoom dots: samples offset slightly left-to-right in legend order around each position; percentages unchanged.",
             fontsize=6.5, color="#555555")
    fig.text(0.075, 0.012, f"Percentages: coverage >= {settings.min_coverage} in {policy}. "
             "% = reads called modified (>= modkit filter threshold) / all reads with a base at the position. "
             "Coverage: all observed sites. + strand only.", fontsize=6.5, color="#555555")
    fig.text(0.98, 0.026, str(page), ha="right", fontsize=7)
    return fig, len(data)


def get_settings(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--experiment", required=True, help="experiment name, prefix of every BED file name")
    ap.add_argument("--beds", nargs="+", required=True,
                    help="<experiment>_<sample>_merged_filtered_pileup_<m6a|2o>.bed[.gz] files")
    ap.add_argument("--targets-json", required=True, help="{transcript: [1-based positions]}")
    ap.add_argument("--out-pdf", required=True, help="the PDF to write")
    ap.add_argument("--min-coverage", type=int, default=10)
    ap.add_argument("--site-filter", choices=["common", "independent"], default="common")
    ap.add_argument("--zoom-window", type=int, default=10,
                    help="number of positions on each side of a target")
    ap.add_argument("--ref", action="append", default=[], metavar="SAMPLE=FASTA",
                    help="indexed reference FASTA of a sample (repeat per sample): keep only the "
                         "modification code of the reference base, and label the zoom panels with it")
    args = ap.parse_args(argv)
    refs = {}
    for item in args.ref:
        if "=" not in item:
            ap.error(f"--ref takes SAMPLE=FASTA, got {item!r}")
        s, f = item.split("=", 1)
        refs[s] = f
    if args.min_coverage < 0:
        ap.error("--min-coverage must be >= 0")
    if args.zoom_window < 1:
        ap.error("--zoom-window must be >= 1")
    return argparse.Namespace(
        experiment=args.experiment, beds=args.beds, targets=args.targets_json,
        out_pdf=Path(args.out_pdf), min_coverage=args.min_coverage,
        site_filter=args.site_filter, window=args.zoom_window, refs=refs,
    )


def main(argv=None):
    settings = get_settings(argv)
    targets = read_targets(settings.targets)
    carriers = read_carriers(settings.targets)
    refs = REF_SEQS if settings.refs else None
    groups, _ = read_data(settings.beds, settings.experiment, targets, settings.refs or None)
    # the transcripts of --targets-json, in their order; m6A pages first
    jobs = []
    for experiment, assay in sorted(groups, key=lambda k: k[1] != "m6a"):
        present = {t for df in groups[(experiment, assay)].values() for t in df.transcript.unique()}
        jobs.extend((experiment, assay, t) for t in targets if t in present or t in carriers)
    out_pdf = settings.out_pdf
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                         "pdf.compression": 6, "pdf.fonttype": 42})
    tmp = out_pdf.with_name(out_pdf.name + ".tmp.pdf")
    with PdfPages(tmp) as pdf:
        if not jobs:
            # still write a (one-page) PDF so the gwf target completes
            fig = plt.figure(figsize=(11.69, 8.27), facecolor="white")
            fig.text(0.5, 0.5, "No modkit rows for the transcripts of --targets-json", ha="center")
            pdf.savefig(fig)
            plt.close(fig)
        for page, (experiment, assay, transcript) in enumerate(jobs, 1):
            sample_data = groups[(experiment, assay)]
            # only the samples whose reference holds the transcript, so the "common" site filter and
            # the legend ignore samples that cannot have it; a carrier without coverage stays in
            samples = sorted(s for s in sample_data if transcript not in carriers or s in carriers[transcript])
            frames = [sample_data[s][sample_data[s].transcript == transcript] for s in samples]
            raw = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
            page_targets = targets.get(transcript, [])
            if raw.empty:
                fig, count = plt.figure(figsize=(11.69, 8.27), facecolor="white"), 0
                fig.text(0.5, 0.5, f"{experiment} | {LABELS[assay]}\n{transcript}\n\nno modkit rows for this "
                         f"transcript in the samples that carry it ({', '.join(samples) or 'none'})",
                         ha="center", va="center")
            else:
                seq = next((refs[s][transcript] for s in samples
                            if refs and s in refs and transcript in refs[s]), None)
                fig, count = plot_page(experiment, assay, transcript, raw, samples, page_targets, settings, page,
                                       seq=seq)
            pdf.savefig(fig)
            plt.close(fig)
            print(f"{out_pdf.name}: page {page}/{len(jobs)}: {experiment} / {assay} / {transcript} "
                  f"({count:,} filtered rows)", flush=True)
    tmp.replace(out_pdf)
    print(f"Saved {out_pdf} ({out_pdf.stat().st_size / 1024:.0f} KiB)")


if __name__ == "__main__":
    main()
