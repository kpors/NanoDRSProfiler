#!/usr/bin/env python3
"""Build the splicing tables for one construct.

Inputs are the spliced realignments of each sample onto the construct and the
IsoQuant run on them. Outputs (all coordinates 1-based, on the construct):

  <construct>_reads.tsv.gz        one row per read: exons, junctions, poly(A), IsoQuant isoform
  <construct>_junctions.tsv       per junction and sample: spliced / retained / alternative reads
  <construct>_splice_patterns.tsv per junction chain and sample: read counts and poly(A)
  <construct>_isoforms.tsv        per IsoQuant isoform and sample: unique reads, fraction, poly(A)
  <construct>_isoforms.gtf        IsoQuant transcript models (for IGV)
  <construct>_qc.tsv              per sample read counts through the pipeline

Checked for IsoQuant >= 4 with --genedb (the pipeline passes the target's annotation when
it has one): the files read
here keep their names (<prefix>/<prefix>.transcript_models.gtf, known + novel models, and
<prefix>/<prefix>.transcript_model_reads.tsv.gz in the read_info format with the columns
read_id, isoform_id, isoform_assignment_type, classification), and
<prefix>.discovered_transcript_grouped_<strategy>_counts.tsv still matches the glob below.
"""
import argparse
import glob
import gzip
import os
import shutil
import sys
from collections import Counter

import numpy as np
import pandas as pd
import pysam

UNIQUE = {"unique", "unique_minor_difference"}
CANONICAL = {"GT-AG", "GC-AG", "AT-AC"}
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--construct", required=True)
    p.add_argument("--reference", required=True, help="FASTA of the construct")
    p.add_argument("--sample", nargs=3, action="append", required=True, metavar=("NAME", "CONDITION", "BAM"),
                   help="realigned BAM of one sample; repeat per sample")
    p.add_argument("--selection", nargs="*", default=[], help="read_selection.tsv files from the extraction step")
    p.add_argument("--isoquant-dir", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--polya-tag", default="pt")
    p.add_argument("--min-intron-length", type=int, default=20)
    p.add_argument("--junction-tolerance", type=int, default=5)
    p.add_argument("--min-junction-reads", type=int, default=5)
    p.add_argument("--span-anchor", type=int, default=10,
                   help="a read spans a junction when it covers this many nt beyond both ends")
    return p.parse_args()


def revcomp(s):
    return s.upper().translate(COMPLEMENT)[::-1]


def load_reads(name, condition, bam_path, args):
    rows = []
    supplementary = set()
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary:
                continue
            if r.is_supplementary:
                supplementary.add(r.query_name)
                continue
            introns = []
            pos = r.reference_start
            for op, length in r.cigartuples:
                if op == 3 and length >= args.min_intron_length:
                    introns.append((pos + 1, pos + length))
                if op in (0, 2, 3, 7, 8):
                    pos += length
            polya = np.nan
            if r.has_tag(args.polya_tag):
                value = r.get_tag(args.polya_tag)
                if isinstance(value, (int, float)) and value > 0:
                    polya = float(value)
            rows.append({
                "sample": name, "condition": condition, "read_id": r.query_name,
                "strand": "-" if r.is_reverse else "+",
                "start": r.reference_start + 1, "end": r.reference_end,
                "mapq": r.mapping_quality, "raw_introns": introns, "polyA_length": polya,
            })
    for row in rows:
        row["has_supplementary"] = row["read_id"] in supplementary
    return rows


def snap_junctions(reads, tolerance, min_reads):
    """Map each observed intron to a well-supported junction within `tolerance` nt."""
    counts = Counter((j, r["strand"]) for r in reads for j in r["raw_introns"])
    anchors = []
    for (j, strand), n in counts.most_common():
        if n < min_reads:
            break
        if not any(s == strand and abs(a[0] - j[0]) <= tolerance and abs(a[1] - j[1]) <= tolerance
                   for a, s in anchors):
            anchors.append((j, strand))
    mapping = {}
    for (j, strand) in counts:
        near = [(abs(a[0] - j[0]) + abs(a[1] - j[1]), a) for a, s in anchors
                if s == strand and abs(a[0] - j[0]) <= tolerance and abs(a[1] - j[1]) <= tolerance]
        mapping[(j, strand)] = min(near)[1] if near else j
    return mapping


def motif(seq, start, end, strand):
    donor, acceptor = seq[start - 1:start + 1].upper(), seq[end - 2:end].upper()
    if strand == "-":
        donor, acceptor = revcomp(acceptor), revcomp(donor)
    return f"{donor}-{acceptor}"


def exons_from(start, end, introns):
    exons, cur = [], start
    for s, e in introns:
        exons.append((cur, s - 1))
        cur = e + 1
    exons.append((cur, end))
    return exons


def fmt_ranges(ranges):
    return ",".join(f"{s}-{e}" for s, e in ranges) if ranges else "."


def read_isoquant(isoquant_dir, construct):
    sample_dir = os.path.join(isoquant_dir, construct)
    gtf = os.path.join(sample_dir, f"{construct}.transcript_models.gtf")
    reads_tsv = os.path.join(sample_dir, f"{construct}.transcript_model_reads.tsv.gz")
    models = {}
    if os.path.exists(gtf):
        with open(gtf) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "exon":
                    continue
                tid = f[8].split('transcript_id "')[1].split('"')[0]
                models.setdefault(tid, {"strand": f[6], "exons": []})["exons"].append((int(f[3]), int(f[4])))
    for m in models.values():
        m["exons"].sort()
    assignments = pd.DataFrame(columns=["read_id", "isoform_id", "isoform_assignment_type", "classification"])
    if os.path.exists(reads_tsv):
        with gzip.open(reads_tsv, "rt") as fh:
            lines = [l for l in fh if not l.startswith("#")]
        if lines:
            from io import StringIO
            df = pd.read_csv(StringIO("".join(lines)), sep="\t", dtype=str)
            assignments = df[["read_id", "isoform_id", "isoform_assignment_type", "classification"]]
    return models, assignments, gtf


def summarize_assignments(assignments):
    """One row per read: unique isoform, or the list of candidates and the assignment type."""
    out = {}
    for read_id, grp in assignments.groupby("read_id", sort=False):
        types = set(grp["isoform_assignment_type"])
        isoforms = [i for i in grp["isoform_id"] if i not in (".", "")]
        if len(grp) == 1 and types & UNIQUE:
            out[read_id] = (isoforms[0] if isoforms else ".", grp["isoform_assignment_type"].iloc[0],
                            grp["classification"].iloc[0])
        else:
            out[read_id] = (";".join(sorted(set(isoforms))) or ".", sorted(types)[0] if len(types) == 1 else
                            "ambiguous", ";".join(sorted(set(grp["classification"]))))
    return out


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    c = args.construct
    seq = pysam.FastaFile(args.reference).fetch(c)
    samples = [(n, cond) for n, cond, _ in args.sample]

    reads = []
    for name, cond, bam in args.sample:
        reads.extend(load_reads(name, cond, bam, args))

    # junctions: snap ONT wobble onto well-supported junctions
    mapping = snap_junctions(reads, args.junction_tolerance, args.min_junction_reads)
    for r in reads:
        snapped = sorted({mapping[(j, r["strand"])] for j in r["raw_introns"]})
        r["introns"] = snapped
    totals = Counter((j, r["strand"]) for r in reads for j in r["introns"])
    supported = sorted((j, s) for (j, s), n in totals.items() if n >= args.min_junction_reads)
    junction_id = {key: f"J{i + 1}" for i, key in enumerate(supported)}

    models, assignments, gtf = read_isoquant(args.isoquant_dir, c)
    per_read = summarize_assignments(assignments)

    for r in reads:
        ids = [junction_id.get((j, r["strand"]), f"{j[0]}-{j[1]}") for j in r["introns"]]
        if ids:
            r["junction_chain"] = "+".join(ids)
        elif any(s == r["strand"] and r["start"] <= j[0] - args.span_anchor and r["end"] >= j[1] + args.span_anchor
                 for j, s in supported):
            r["junction_chain"] = "unspliced"       # covers an intron without splicing it
        else:
            r["junction_chain"] = "no_junction_covered"   # too short to tell, e.g. a 5'-truncated read
        r["n_introns"] = len(r["introns"])
        r["exons"] = fmt_ranges(exons_from(r["start"], r["end"], r["introns"]))
        iso, atype, cls = per_read.get(r["read_id"], (".", "not_assigned", "."))
        r.update(isoquant_isoform=iso, isoquant_assignment=atype, isoquant_classification=cls)

    read_df = pd.DataFrame(reads)
    read_cols = ["sample", "condition", "read_id", "strand", "start", "end", "exons", "junction_chain",
                 "n_introns", "polyA_length", "isoquant_isoform", "isoquant_assignment",
                 "isoquant_classification", "mapq", "has_supplementary"]
    if read_df.empty:
        read_df = pd.DataFrame(columns=read_cols + ["raw_introns", "introns"])
    out_reads = read_df.copy()
    out_reads["raw_introns"] = out_reads["raw_introns"].map(fmt_ranges) if len(out_reads) else []
    out_reads[read_cols + ["raw_introns"]].to_csv(os.path.join(args.outdir, f"{c}_reads.tsv.gz"),
                                                  sep="\t", index=False, na_rep="NA")

    # junction usage per sample
    rows = []
    for (j, strand) in supported:
        s, e = j
        for name, cond in samples:
            sub = [r for r in reads if r["sample"] == name and r["strand"] == strand
                   and r["start"] <= s - args.span_anchor and r["end"] >= e + args.span_anchor]
            spliced = sum(1 for r in sub if j in r["introns"])
            other = sum(1 for r in sub if j not in r["introns"]
                        and any(a <= e and b >= s for a, b in r["introns"]))
            retained = len(sub) - spliced - other
            n = len(sub)
            rows.append({
                "construct": c, "junction_id": junction_id[(j, strand)], "start": s, "end": e,
                "intron_length": e - s + 1, "strand": strand, "motif": motif(seq, s, e, strand),
                "canonical": motif(seq, s, e, strand) in CANONICAL, "total_reads_all_samples": totals[(j, strand)],
                "sample": name, "condition": cond, "n_spanning": n, "n_spliced": spliced,
                "n_retained": retained, "n_alternative": other,
                "frac_spliced": spliced / n if n else np.nan, "frac_retained": retained / n if n else np.nan,
            })
    junction_cols = ["construct", "junction_id", "start", "end", "intron_length", "strand", "motif", "canonical",
                     "total_reads_all_samples", "sample", "condition", "n_spanning", "n_spliced", "n_retained",
                     "n_alternative", "frac_spliced", "frac_retained"]
    pd.DataFrame(rows, columns=junction_cols).to_csv(os.path.join(args.outdir, f"{c}_junctions.tsv"),
                                                     sep="\t", index=False, na_rep="NA", float_format="%.4g")

    # junction chains (exact splice patterns) per sample
    rows = []
    if len(read_df):
        sample_totals = read_df.groupby("sample").size()
        for (chain, name), grp in read_df.groupby(["junction_chain", "sample"]):
            rows.append({"construct": c, "junction_chain": chain, "n_introns": grp["n_introns"].iloc[0],
                         "sample": name, "condition": grp["condition"].iloc[0], "n_reads": len(grp),
                         "fraction": len(grp) / sample_totals[name],
                         "polyA_median": grp["polyA_length"].median(), "polyA_n": grp["polyA_length"].notna().sum()})
    pattern_df = pd.DataFrame(rows, columns=["construct", "junction_chain", "n_introns", "sample", "condition",
                                             "n_reads", "fraction", "polyA_median", "polyA_n"])
    if len(pattern_df):
        order = pattern_df.groupby("junction_chain")["n_reads"].sum().sort_values(ascending=False)
        pattern_df["total_reads_all_samples"] = pattern_df["junction_chain"].map(order)
        pattern_df = pattern_df.sort_values(["total_reads_all_samples", "junction_chain", "sample"],
                                            ascending=[False, True, True])
    pattern_df.to_csv(os.path.join(args.outdir, f"{c}_splice_patterns.tsv"), sep="\t", index=False,
                      na_rep="NA", float_format="%.4g")

    # IsoQuant isoforms per sample, counted from unique read assignments
    rows = []
    unique = read_df[read_df["isoquant_assignment"].isin(UNIQUE)] if len(read_df) else read_df
    for tid, m in models.items():
        introns = [(a[1] + 1, b[0] - 1) for a, b in zip(m["exons"], m["exons"][1:])]
        chain = []
        for j in introns:
            key = mapping.get((j, m["strand"]), j)
            near = [junction_id[k] for k in junction_id if k[1] == m["strand"]
                    and abs(k[0][0] - key[0]) <= args.junction_tolerance
                    and abs(k[0][1] - key[1]) <= args.junction_tolerance]
            chain.append(near[0] if near else f"{j[0]}-{j[1]}")
        for name, cond in samples:
            sub = unique[(unique["sample"] == name)] if len(unique) else unique
            n_sample = len(sub)
            iso = sub[sub["isoquant_isoform"] == tid] if n_sample else sub
            rows.append({
                "construct": c, "isoform_id": tid, "junction_chain": "+".join(chain) if chain else "unspliced",
                "n_exons": len(m["exons"]), "exons": fmt_ranges(m["exons"]), "strand": m["strand"],
                "sample": name, "condition": cond, "n_reads": len(iso),
                "fraction": len(iso) / n_sample if n_sample else np.nan,
                "polyA_median": iso["polyA_length"].median() if len(iso) else np.nan,
                "polyA_mean": iso["polyA_length"].mean() if len(iso) else np.nan,
                "polyA_n": int(iso["polyA_length"].notna().sum()) if len(iso) else 0,
            })
    iso_df = pd.DataFrame(rows, columns=["construct", "isoform_id", "junction_chain", "n_exons", "exons", "strand",
                                         "sample", "condition", "n_reads", "fraction", "polyA_median",
                                         "polyA_mean", "polyA_n"])
    # total_reads_all_samples is always a column, also when IsoQuant built no models (header-only table)
    order = iso_df.groupby("isoform_id")["n_reads"].sum()
    iso_df["total_reads_all_samples"] = iso_df["isoform_id"].map(order)
    if len(iso_df):
        iso_df = iso_df.sort_values(["total_reads_all_samples", "isoform_id", "sample"], ascending=[False, True, True])
    iso_df.to_csv(os.path.join(args.outdir, f"{c}_isoforms.tsv"), sep="\t", index=False,
                  na_rep="NA", float_format="%.4g")
    if os.path.exists(gtf):
        shutil.copy(gtf, os.path.join(args.outdir, f"{c}_isoforms.gtf"))
    else:
        open(os.path.join(args.outdir, f"{c}_isoforms.gtf"), "w").close()
    for f in glob.glob(os.path.join(args.isoquant_dir, c, f"{c}.discovered_transcript_grouped*counts.tsv")):
        shutil.copy(f, os.path.join(args.outdir, f"{c}_isoquant_transcript_counts.tsv"))

    # QC
    selection = pd.concat([pd.read_csv(f, sep="\t") for f in args.selection]) if args.selection else pd.DataFrame()
    rows = []
    for name, cond in samples:
        sub = read_df[read_df["sample"] == name] if len(read_df) else read_df
        row = {"sample": name, "condition": cond, "construct": c}
        if len(selection):
            sel = selection[(selection["sample"] == name) & (selection["construct"] == c)]
            for col in ["primary_alignments", "dropped_low_mapq", "dropped_multimapper", "kept"]:
                row[f"selection_{col}"] = int(sel[col].sum()) if len(sel) else 0
        row.update({
            "realigned": len(sub),
            "spliced": int((sub["n_introns"] > 0).sum()) if len(sub) else 0,
            "unspliced": int((sub["junction_chain"] == "unspliced").sum()) if len(sub) else 0,
            "no_junction_covered": int((sub["junction_chain"] == "no_junction_covered").sum()) if len(sub) else 0,
            "with_polyA_length": int(sub["polyA_length"].notna().sum()) if len(sub) else 0,
            "isoquant_unique": int(sub["isoquant_assignment"].isin(UNIQUE).sum()) if len(sub) else 0,
            "isoquant_ambiguous": int((sub["isoquant_assignment"] == "ambiguous").sum()) if len(sub) else 0,
            "isoquant_other": int((~sub["isoquant_assignment"].isin(UNIQUE | {"ambiguous"})).sum()) if len(sub) else 0,
        })
        rows.append(row)
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, f"{c}_qc.tsv"), sep="\t", index=False)
    print(f"{c}: {len(read_df)} reads, {len(supported)} junctions, {len(models)} IsoQuant isoforms", file=sys.stderr)


if __name__ == "__main__":
    main()
