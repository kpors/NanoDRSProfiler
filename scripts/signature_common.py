#!/usr/bin/env python3
"""
signature_common.py
===================
Shared code of the modification-signature figure (plot_modification_signature.py) and the
per-read current PDF (plot_per_read_current.py): plot style, the Uncalled4 convert TSV loader,
and Dorado's modified-base calls at a position (MM/ML tags), counted like the zoom plot.

Column naming: `uncalled4 convert` labels its columns "<group>.<layer>" (seq.pos, aln.read_id,
dtw.current, seq.kmer, ...); load_convert() strips the group prefix.
"""

import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as transforms

NA_VALUES = ["*", "NA", "nan", ""]

# Uncalled4 reports 0-based reference positions (seq.pos in convert, "ref" in
# refstats): the 9-mer reported at seq.pos P spans 1-based P-3..P+5, i.e. it
# is centred on 1-based base P+1 (checked against the FASTA on real output).
# Both loaders add this offset so everything downstream is 1-based, matching
# SITES in workflow_config.py, the FASTA, IGV and the Dorado BAM lookups.
UNCALLED4_POS_OFFSET = 1

MODKIT_THRESHOLD = 0.8    # modbase probability marked in the Dorado panel
MAX_DOTS = 200            # max dots drawn per box in the Dorado panel

TEST_COLOR = "#c1440e"     # focal series (test / putatively modified)
CONTROL_COLOR = "#4a4a4a"  # comparator (control / unmodified)

# Dorado / modkit modification codes -> names shown on the x-axis of panel C.
# Codes that are not listed are shown as-is.
# Dorado modification code -> its canonical base as written in the BAM (U as T)
CODE_BASE = {"a": "A", "17596": "A", "69426": "A", "m": "C", "19228": "C", "19229": "G",
             "17802": "T", "19227": "T"}

MOD_NAMES = {
    "a": "m6A",
    "17596": "Inosine",
    "69426": "2'O-meA",
    "m": "m5C",
    "19228": "2'O-meC",
    "19229": "2'O-meG",
    "17802": "Pseudouridine",
    "19227": "2'O-meU",
}


# ---------------------------------------------------------------------------
# Portable publication-style rcParams (kept self-contained -- this script
# ships and runs on the cluster, where the figure-style skill is not
# available).
# ---------------------------------------------------------------------------
def apply_style():
    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "font.size": 8,
            "axes.titlesize": 8,
            "axes.titleweight": "regular",
            "axes.labelsize": 8,
            "xtick.labelsize": 6,
            "ytick.labelsize": 6,
            "legend.fontsize": 7,
            "legend.frameon": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "svg.fonttype": "none",
        }
    )


# ---------------------------------------------------------------------------
# TSV loading and flexible column resolution
# ---------------------------------------------------------------------------
def load_tsv(path):
    # uncalled4 convert writes nothing (not even a header) when no read covers
    # the region, and the Refstats step writes an empty file in that case too
    if os.path.getsize(path) == 0:
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t", na_values=NA_VALUES)
    return df


def load_convert(path):
    """Load an `uncalled4 convert --tsv-out` TSV, whose columns are labelled
    "<group>.<layer>" (seq.pos, aln.read_id, dtw.current, seq.kmer, ...),
    and strip the group prefix so the rest of this script can refer to
    plain names (pos, read_id, current, start, length, kmer)."""
    df = load_tsv(path)
    if len(df.columns) == 0:
        return pd.DataFrame(columns=["pos", "read_id", "current", "current_sd", "dwell",
                                     "model_diff", "start", "length", "kmer"])
    short = [c.split(".", 1)[-1] for c in df.columns]
    if len(set(short)) != len(short):
        sys.exit(f"Ambiguous convert columns in {path} after stripping group prefixes: {list(df.columns)}")
    df.columns = short
    missing = {"pos", "read_id", "current", "start", "length"} - set(short)
    if missing:
        sys.exit(f"convert TSV {path} lacks columns {sorted(missing)}. Columns: {list(df.columns)}")
    df["pos"] += UNCALLED4_POS_OFFSET
    if "strand" in df.columns:  # RNA reads are sense; '-' rows are reads aligned antisense
        df = df[df["strand"] == "+"]
    return df


def resolve_position_col(df, label=""):
    for cand in ("ref_pos", "position", "pos", "ref_itv", "ref"):
        if cand in df.columns:
            return cand
    for c in df.columns:
        if "pos" in c.lower():
            return c
    raise KeyError(
        f"Could not find a reference-position column in {label} among: {list(df.columns)}"
    )


def annotate_outside_whiskers(ax, bp, data, positions, colors, box_width):
    """Write the number and percentage of reads above the upper whisker (T-bar)
    and below the lower whisker next to each box. Whiskers are matplotlib's
    default: the furthest data point within 1.5 x IQR of the box."""
    whiskers = bp["whiskers"]  # two per box: lower, upper
    for k, (vals, x, color) in enumerate(zip(data, positions, colors)):
        vals = np.asarray(vals)
        lo = whiskers[2 * k].get_ydata()[1]
        hi = whiskers[2 * k + 1].get_ydata()[1]
        n = len(vals)
        for y, count, va in ((hi, int((vals > hi).sum()), "bottom"), (lo, int((vals < lo).sum()), "top")):
            ax.text(x + box_width / 2 + 0.04, y, f"{count} ({100 * count / n:.1f}%)" if n else "0",
                    ha="left", va=va, fontsize=5, color=color)


def fmt_p(p):
    """p >= 0.01 with two decimals (0.18), smaller p in scientific notation (9.0e-04)."""
    return f"{p:.2f}" if p >= 0.01 else f"{p:.1e}"


def trans_y(ax):
    """x in axes fraction, y in data coordinates."""
    return transforms.blended_transform_factory(ax.transAxes, ax.transData)


def describe_modbase_models(bam_path):
    """Print the RG header's modbase_models record, if present, so the user
    can map MM-tag codes to plain modification names from their own run."""
    import pysam

    with pysam.AlignmentFile(bam_path, "rb", check_sq=False) as bam:
        for rg in bam.header.to_dict().get("RG", []):
            ds = rg.get("DS", "")
            for field in ds.split():
                if field.startswith("modbase_models="):
                    print(f"[signature] {bam_path} {field}", file=sys.stderr)
                    return
    print(f"[signature] {bam_path}: no modbase_models field found in RG header "
          f"(was --modified-bases set during basecalling?)", file=sys.stderr)


def count_reads_at_position(bam_path, ref_name, position_1based):
    """Number of primary sense (forward-strand) mapped reads with an aligned base (not a deletion)
    at the target reference position."""
    import pysam

    target_ref0 = position_1based - 1
    n = 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(ref_name, target_ref0, target_ref0 + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_reverse:
                continue
            if any(r == target_ref0 for _, r in read.get_aligned_pairs(matches_only=True)):
                n += 1
    return n


def get_modbase_calls_at_position(bam_path, ref_name, position_1based):
    """Return {read_id: [(mod_code, probability), ...]} for every read
    covering the target reference position, decoded from MM/ML tags via
    pysam's `modified_bases`. probability is None if ML did not report a
    quality value for that call."""
    import pysam

    target_ref0 = position_1based - 1
    calls = {}

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(ref_name, target_ref0, target_ref0 + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_reverse:
                continue
            mod_bases = read.modified_bases
            if not mod_bases:
                continue

            # find this read's query position at the target reference position
            query_pos_at_target = None
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                if rpos == target_ref0:
                    query_pos_at_target = qpos
                    break
            if query_pos_at_target is None:
                continue

            read_calls = []
            for (canonical_base, strand, mod_code), positions in mod_bases.items():
                for qpos, qual in positions:
                    if qpos == query_pos_at_target:
                        prob = (qual / 256.0) if qual is not None and qual >= 0 else None
                        read_calls.append((str(mod_code), prob))
            if read_calls:
                calls[read.query_name] = read_calls

    return calls


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
# reference base -> Dorado code of its 2'-O-methyl modification
TWO_OME = {"A": "69426", "C": "19228", "G": "19229", "U": "19227"}


def mm_modes(read):
    """{(base, code): '.' or '?'} from the read's MM tag. '.' (also the default without a mode
    character): a base with no explicit call is unmodified; '?': a base with no call is unknown."""
    modes = {}
    mm = read.get_tag("MM") if read.has_tag("MM") else (read.get_tag("Mm") if read.has_tag("Mm") else "")
    for entry in mm.split(";"):
        head = entry.split(",", 1)[0]
        if len(head) < 3:
            continue
        base, mode = head[0].upper().replace("U", "T"), "."
        codes = head[2:]
        if codes[-1] in ".?":
            codes, mode = codes[:-1], codes[-1]
        for code in ([codes] if codes.isdigit() else list(codes)):
            modes[(base, code)] = mode
    return modes


def site_calls(bam_path, transcript, positions, bases, threshold):
    """Per position, from primary sense reads with an aligned base there:
    probs    Dorado's 2'-O-me probability of the reference base's code (Am at A, ...), every read
             with an explicit call (dots and boxes),
    n_total  reads with an aligned base,
    n_valid  reads whose read base is the reference base and whose most likely call (canonical,
             2'-O-me or another modification of that base; canonical = 1 - the modification
             probabilities) has a probability >= threshold, as modkit pileup --filter-threshold counts,
    k        of those, reads whose most likely call is the 2'-O-me code,
    reads    [(read base, most likely call, its probability)] (lower panel at the position).
    Probabilities from ML as (q + 0.5) / 256 for the call (modkit), q / 256 for the dots."""
    import pysam

    lo, hi = min(positions) - 1, max(positions)          # 0-based half-open
    out = {p: {"probs": [], "n_total": 0, "n_valid": 0, "k": 0, "reads": []} for p in positions}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(transcript, max(lo, 0), hi):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_reverse:
                continue
            ref_to_q = {r: q for q, r in read.get_aligned_pairs(matches_only=True) if lo <= r < hi}
            if not ref_to_q:
                continue
            modes = mm_modes(read)
            by_q = {}                                  # query pos -> {code: ML value}
            for (_base, _strand, code), calls in (read.modified_bases or {}).items():
                for q, qual in calls:
                    if qual is not None and qual >= 0:
                        by_q.setdefault(q, {})[str(code)] = qual
            seq = read.query_sequence or ""
            for r0, q in ref_to_q.items():
                p = r0 + 1
                site = out[p]
                site["n_total"] += 1
                ref = bases.get(p, "").replace("U", "T")
                read_base = seq[q].upper().replace("U", "T") if q < len(seq) else ""
                two_ome = TWO_OME.get(bases.get(p, ""))
                quals = by_q.get(q, {})
                if two_ome and two_ome in quals:
                    site["probs"].append(quals[two_ome] / 256.0)
                # modkit-style call at this read base
                codes = [c for (b_, c) in modes if b_ == read_base]
                if not codes:
                    continue
                probs, unknown = {}, False
                for c in codes:
                    if c in quals:
                        probs[c] = (quals[c] + 0.5) / 256.0
                    elif modes[(read_base, c)] == ".":
                        probs[c] = 0.0
                    else:
                        unknown = True
                if unknown:
                    continue                                   # no call (modkit: N_nocall)
                probs["canonical"] = max(0.0, 1.0 - sum(probs.values()))
                best = max(probs, key=probs.get)
                site["reads"].append((read_base, best, probs[best]))
                if read_base != ref or probs[best] < threshold:
                    continue                                   # modkit: N_diff / N_fail
                site["n_valid"] += 1
                if best == two_ome:
                    site["k"] += 1
    return out


def lower_panel_pct(calls, threshold):
    """For dorado_panel: (code, (read calls, n_total)) -> (k, %, n_total) at the position of interest,
    counted like the middle panel: reads whose most likely call is that code with probability >= threshold,
    out of all reads covering the position."""
    def pct(code, read_calls, base):
        read_calls, n_total = read_calls if read_calls else ([], 0)
        k = sum(1 for rb, best, p in read_calls if rb == base and best == code and p >= threshold)
        return k, (100 * k / n_total if n_total else 0.0), n_total
    return pct


def dorado_panel(ax_c, args, threshold_label=True, threshold=MODKIT_THRESHOLD, counted=None):
    """Panel C: Dorado's own modified-base call probabilities at args.position, one group per
    modification code (also the lower panel of plot_modification_signature_v2.py). Without a
    control BAM (args.single_sample, single-sample figure) only the test sample is drawn.
    counted: (pct_fn, {sample colour: ([(read base, most likely call, probability)], n_total)}) ->
    the numbers above the boxes are reads called that modification (most likely call >= threshold) out
    of all reads covering the position, and n below is that read count."""
    single = getattr(args, "single_sample", False)
    if args.skip_modbase_panel or not args.dorado_bam_test or not (args.dorado_bam_control or single):
        ax_c.axis("off")
        ax_c.text(0.5, 0.5, "Dorado modbase panel skipped (no BAMs given / --skip-modbase-panel)",
                  ha="center", va="center", fontsize=8, color="grey")
    else:
        describe_modbase_models(args.dorado_bam_test)
        if not single:
            describe_modbase_models(args.dorado_bam_control)

        calls_test = get_modbase_calls_at_position(args.dorado_bam_test, args.transcript, args.position)
        calls_ctrl = ({} if single else
                      get_modbase_calls_at_position(args.dorado_bam_control, args.transcript, args.position))
        # reads with an aligned base at the position, per sample (denominator of the >= threshold %)
        n_total_test = count_reads_at_position(args.dorado_bam_test, args.transcript, args.position)
        n_total_ctrl = 0 if single else count_reads_at_position(args.dorado_bam_control, args.transcript,
                                                                args.position)
        n_total = {TEST_COLOR: n_total_test, CONTROL_COLOR: n_total_ctrl}
        if counted is None and getattr(args, "ref_fasta", None):
            # same counting as signature_v2 and the zoom plot: reads called the modification (most
            # likely call >= threshold) out of all reads covering the position
            import pysam
            with pysam.FastaFile(args.ref_fasta) as fa:
                base = fa.fetch(args.transcript, args.position - 1, args.position).upper().replace("T", "U")
            reads_at = {}
            for color, bam in ((TEST_COLOR, args.dorado_bam_test), (CONTROL_COLOR, args.dorado_bam_control)):
                if bam:
                    c = site_calls(bam, args.transcript, [args.position], {args.position: base}, threshold)
                    reads_at[color] = (c[args.position]["reads"], c[args.position]["n_total"])
            counted = (lower_panel_pct(None, threshold), reads_at)

        # flatten to {mod_code: [probabilities]} per sample
        def flatten(calls):
            out = {}
            for read_calls in calls.values():
                for code, prob in read_calls:
                    if prob is not None:
                        out.setdefault(code, []).append(prob)
            return out

        flat_test = flatten(calls_test)
        flat_ctrl = flatten(calls_ctrl)
        codes = sorted(set(flat_test) | set(flat_ctrl), key=lambda c: (MOD_NAMES.get(c, c)))

        print(
            f"[signature] modification codes found at "
            f"{args.transcript}:{args.position}: "
            f"{ {c: MOD_NAMES.get(c, '?') for c in codes} }",
            file=sys.stderr,
        )

        if codes:
            positions, box_data, colors, ticklabels, group_centres, box_codes = [], [], [], [], [], []
            x = 0
            for code in codes:
                group = []
                for probs, color in [(flat_test.get(code, []), TEST_COLOR),
                                     (flat_ctrl.get(code, []), CONTROL_COLOR)][:1 if single else 2]:
                    if probs:
                        box_data.append(probs)
                        positions.append(x)
                        colors.append(color)
                        box_codes.append(code)
                        ticklabels.append(f"n=\n{len(probs)}")
                    group.append(x)
                    x += 1.3
                group_centres.append((np.mean(group), MOD_NAMES.get(code, code)))
                x += 0.8

            bp = ax_c.boxplot(box_data, positions=positions, widths=0.7, showfliers=False, patch_artist=True)
            for patch, color in zip(bp["boxes"], colors):
                patch.set_facecolor(color)
                patch.set_alpha(0.25)
                patch.set_edgecolor(color)
            for median, color in zip(bp["medians"], colors):
                median.set_color(color)
            # reads at or above the modkit threshold, above each box, as % of all reads
            # covering the position in that sample (n_total), not only reads with a call
            for i, (pos, probs, color) in enumerate(zip(positions, box_data, colors)):
                if counted:
                    pct_fn, reads_at = counted
                    base = CODE_BASE.get(box_codes[i], "")
                    k, pct, n_valid = pct_fn(box_codes[i], reads_at.get(color, []), base)
                    ticklabels[i] = f"n=\n{n_valid}"
                else:
                    k = int((np.asarray(probs) >= threshold).sum())
                    pct = 100 * k / n_total[color] if n_total[color] else 0.0
                ax_c.text(pos, 1.08, f"{k}\n({pct:.1f}%)",
                          ha="center", va="bottom", fontsize=5.5, color=color)

            # at most MAX_DOTS dots per box (random subset) so large n stays readable;
            # boxes and n are always computed from all reads
            rng = np.random.default_rng(1)
            for pos, probs, color in zip(positions, box_data, colors):
                shown = np.asarray(probs)
                if len(shown) > MAX_DOTS:
                    shown = rng.choice(shown, MAX_DOTS, replace=False)
                jitter = rng.normal(0, 0.08, size=len(shown))
                ax_c.scatter(np.full(len(shown), pos) + jitter, shown, s=4, color=color, alpha=0.35, linewidths=0)

            ax_c.set_xticks(positions)
            ax_c.set_xticklabels(ticklabels, fontsize=5.5, linespacing=0.9)
            for label, color in zip(ax_c.get_xticklabels(), colors):
                label.set_color(color)
            # modification name centred under each group, below the n labels
            trans = transforms.blended_transform_factory(ax_c.transData, ax_c.transAxes)
            for centre, name in group_centres:
                ax_c.text(centre, -0.27, name, transform=trans, ha="center", va="top", fontsize=7)
            ax_c.set_xlim(-0.9, x - 1.2)
            ax_c.set_ylim(-0.05, 1.27)
            ax_c.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
            ax_c.axhspan(threshold, 1.05, color="#3b6ea8", alpha=0.07, lw=0, zorder=0)
            ax_c.axhline(threshold, color="#3b6ea8", ls="--", lw=0.8, zorder=0)
            ax_c.text(1.0, threshold, f" ≥ {threshold:g}" + ("\n modkit\n threshold" if threshold_label else ""),
                      transform=trans_y(ax_c),
                      ha="left", va="center", fontsize=6, color="#3b6ea8")
            ax_c.set_ylabel("Dorado modbase\nprobability")
            # one n_total per sample, in legend order (test | control)
            ax_c.set_title(f"Dorado's modified-base calls at position {args.position} "
                           f"(n_total={n_total_test}" + ("" if single else f" | {n_total_ctrl}") + ")", loc="left")
        else:
            ax_c.axis("off")
            ax_c.text(0.5, 0.5, "no Dorado modbase calls found at this position in either sample",
                      ha="center", va="center", fontsize=8, color="grey")


def no_reads_figure(args, conv_test, conv_ctrl):
    """Placeholder PNG when a sample has no Uncalled4 reads on the transcript,
    so the comparison's PDF still gets a page saying so."""
    site = f"Reference position {args.position}" + (f", {args.site_name}" if args.site_name else "")
    counts = (f"{args.test_name}: {conv_test['read_id'].nunique()} reads, "
              f"{args.control_name}: {conv_ctrl['read_id'].nunique()} reads in the region")
    fig, ax = plt.subplots(figsize=(6.5, 2.5))
    fig.suptitle(f"{args.transcript}\n{site}", fontsize=9, y=1.01)
    ax.axis("off")
    ax.text(0.5, 0.5, f"No Uncalled4 comparison: a sample has no reads here\n{counts}",
            transform=ax.transAxes, ha="center", va="center", fontsize=8, color="grey")
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, bbox_inches="tight")
    print(f"[signature] no reads for {args.transcript}:{args.position} ({counts}); "
          f"wrote placeholder {args.out}", file=sys.stderr)
