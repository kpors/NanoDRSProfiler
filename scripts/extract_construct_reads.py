#!/usr/bin/env python3
"""Pull the reads of one sample whose primary alignment is on an isoform target.

Each target has a reference GROUP: the
reference sequences its reads may align to (a construct and its discovered
<id>__* isoforms, or all transcripts of a gene). The input is the sample's
aligned BAM WITH secondary alignments (dorado aligner -N 10).

A read is kept for target T when
  * its primary alignment is on any member of T's group,
  * the primary alignment has MAPQ >= --min-mapq, and
  * (with --drop-multimappers) the read has no secondary alignment to a
    reference OUTSIDE T's group. Secondary alignments to other members of the
    group (other isoforms of the same gene) are expected and do not count.

Kept reads are written as FASTQ (<target>.fastq.gz) in their original
(sequenced) orientation, with the requested BAM tags (e.g. dorado's pt, MM, ML)
in the read comment so that `minimap2 -y` copies them into the realigned BAM.
read_selection.tsv has one row per target (column `construct` = target id).
"""
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
from collections import Counter

import pysam

COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bam", required=True, help="coordinate-sorted BAM of the sample")
    p.add_argument("--target", nargs=2, action="append", required=True, metavar=("ID", "GROUP_FILE"),
                   help="target id and a file with its group's reference names (one per line); repeat per target")
    p.add_argument("--outdir", required=True, help="writes <target>.fastq.gz and read_selection.tsv here")
    p.add_argument("--sample", required=True)
    p.add_argument("--min-mapq", type=int, default=1)
    p.add_argument("--drop-multimappers", action="store_true")
    p.add_argument("--keep-tags", nargs="*", default=["pt", "MM", "ML", "MN"])
    p.add_argument("--threads", type=int, default=1)
    return p.parse_args()


def open_bam(path, outdir, threads):
    """Open the BAM, building an index in outdir when it has none next to it."""
    for idx in (path + ".bai", os.path.splitext(path)[0] + ".bai", path + ".csi"):
        if os.path.exists(idx):
            return pysam.AlignmentFile(path, "rb", threads=threads)
    idx = os.path.join(outdir, os.path.basename(path) + ".bai")
    print(f"No index found for {path}, writing one to {idx}", file=sys.stderr)
    pysam.index("-@", str(threads), path, idx)
    return pysam.AlignmentFile(path, "rb", index_filename=idx, threads=threads)


def is_primary(read):
    return not (read.is_unmapped or read.is_secondary or read.is_supplementary)


def secondary_alignments(bam_path, names, threads, tmpdir):
    """{name: set of reference names of its secondary alignments}, for `names`."""
    if not names:
        return {}
    name_file = os.path.join(tmpdir, "candidates.txt")
    with open(name_file, "w") as fh:
        fh.write("\n".join(sorted(names)) + "\n")
    cmd = ["samtools", "view", "-@", str(threads), "-f", "0x100", "-N", name_file, bam_path]
    found = {}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            f = line.split("\t", 3)
            found.setdefault(f[0], set()).add(f[2])
    if proc.returncode != 0:
        sys.exit(f"samtools view failed on {bam_path}")
    return found


def multimapper_names(candidates, groups, secondaries):
    """{target: names} of candidate reads with a secondary alignment outside the target's group."""
    out = {t: set() for t in candidates}
    for target, names in candidates.items():
        group = groups[target]
        for name in names:
            if secondaries.get(name, set()) - group:
                out[target].add(name)
    return out


def read_groups(target_args):
    """[(target, [members])] in command-line order, from --target ID FILE pairs."""
    groups = []
    for target, path in target_args:
        with open(path) as fh:
            members = [l.strip() for l in fh if l.strip() and not l.startswith("#")]
        if not members:
            sys.exit(f"{path}: empty reference group for target {target}")
        groups.append((target, members))
    if len({t for t, _ in groups}) != len(groups):
        sys.exit("target ids must be unique")
    return groups


def fastq_record(read, keep_tags):
    fields = read.to_string().split("\t")
    seq, qual = fields[9], fields[10]
    if qual == "*":
        qual = "!" * len(seq)
    if read.is_reverse:
        seq = seq.translate(COMPLEMENT)[::-1]
        qual = qual[::-1]
    # SAM text of the optional fields is exactly what minimap2 -y expects in the comment
    tags = [f for f in fields[11:] if f[:2] in keep_tags]
    header = "\t".join([read.query_name] + tags)
    return f"@{header}\n{seq}\n+\n{qual}\n"


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    keep_tags = set(args.keep_tags)
    bam = open_bam(args.bam, args.outdir, args.threads)
    target_groups = read_groups(args.target)
    targets = [t for t, _ in target_groups]
    members = dict(target_groups)
    groups = {t: set(m) for t, m in target_groups}
    refs = set(bam.references)
    for t, m in target_groups:
        missing = [r for r in m if r not in refs]
        if missing:
            sys.exit(f"{args.bam}: reference(s) {', '.join(missing[:5])} of target {t} are not in the BAM header. "
                     f"Was the BAM aligned to the experiment reference?")

    # pass 1: candidate reads, i.e. primary alignments on a group member
    stats = {t: Counter() for t in targets}
    candidates = {t: set() for t in targets}
    for target in targets:
        for ref in members[target]:
            for read in bam.fetch(ref):
                if read.is_secondary:
                    # secondary alignment on a group member: expected with -N for isoforms
                    stats[target]["secondary_alignments_in_group"] += 1
                    continue
                if not is_primary(read):
                    continue
                stats[target]["primary_alignments"] += 1
                if read.mapping_quality < args.min_mapq:
                    stats[target]["dropped_low_mapq"] += 1
                    continue
                if read.query_sequence is None:
                    stats[target]["dropped_no_sequence"] += 1
                    continue
                candidates[target].add(read.query_name)

    # pass 2: drop multimappers (reads with a secondary alignment outside the group)
    if args.drop_multimappers:
        all_names = set().union(*candidates.values())
        with tempfile.TemporaryDirectory(dir=args.outdir) as tmpdir:
            secondaries = secondary_alignments(args.bam, all_names, args.threads, tmpdir)
        multi = multimapper_names(candidates, groups, secondaries)
        for target, names in multi.items():
            candidates[target] -= names
            stats[target]["dropped_multimapper"] += len(names)

    # pass 3: write the kept reads
    for target in targets:
        out = os.path.join(args.outdir, f"{target}.fastq.gz")
        with gzip.open(out + ".tmp", "wt", compresslevel=4) as fh:
            for ref in members[target]:
                for read in bam.fetch(ref):
                    if is_primary(read) and read.query_name in candidates[target]:
                        fh.write(fastq_record(read, keep_tags))
                        stats[target]["kept"] += 1
        os.replace(out + ".tmp", out)

    columns = ["group_size", "primary_alignments", "dropped_low_mapq", "dropped_multimapper",
               "dropped_no_sequence", "secondary_alignments_in_group", "kept"]
    for t in targets:
        stats[t]["group_size"] = len(members[t])
    out = os.path.join(args.outdir, "read_selection.tsv")
    with open(out + ".tmp", "w") as fh:
        fh.write("\t".join(["sample", "construct"] + columns) + "\n")
        for target in targets:
            fh.write("\t".join([args.sample, target] + [str(stats[target][c]) for c in columns]) + "\n")
    os.replace(out + ".tmp", out)


if __name__ == "__main__":
    main()
