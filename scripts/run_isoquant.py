#!/usr/bin/env python3
"""Run IsoQuant on the reads of all samples aligned to one construct / gene locus.

Without --genedb IsoQuant runs without an annotation (isoforms are discovered from
the reads); with --genedb the
annotation is passed to IsoQuant and the discovered models extend it.

Samples without any reads on the construct are left out (IsoQuant needs reads in
every BAM it is given). A sentinel file is written when the run has finished, also
when no sample had reads, so that the downstream steps always have an input.
--extended-gtf-out copies <outdir>/<prefix>/<prefix>.extended_annotation.gtf (only
made with --genedb) to a fixed path; it is an empty file when no sample had reads.
"""
import argparse
import os
import shlex
import shutil
import subprocess
import sys

import pysam


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reference", required=True)
    p.add_argument("--bams", nargs="+", required=True)
    p.add_argument("--labels", nargs="+", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--polya-trimmed", default="stranded")
    p.add_argument("--report-novel-unspliced", default="true")
    p.add_argument("--model-construction-strategy", default=None)
    p.add_argument("--bam-tags", default="pt")
    p.add_argument("--extra-args", default="")
    p.add_argument("--genedb", default=None, help="annotation GTF of the reference (optional)")
    p.add_argument("--complete-genedb", action="store_true",
                   help="pass --complete_genedb (GTF already has gene and transcript lines)")
    p.add_argument("--extended-gtf-out", default=None,
                   help="copy IsoQuant's extended annotation here (empty file when IsoQuant is not run)")
    p.add_argument("--done", required=True)
    return p.parse_args()


def mapped_reads(bam):
    with pysam.AlignmentFile(bam, "rb") as fh:
        return fh.mapped


def main():
    args = parse_args()
    if len(args.bams) != len(args.labels):
        sys.exit("--bams and --labels must have the same length")
    pairs = [(b, l) for b, l in zip(args.bams, args.labels) if mapped_reads(b) > 0]
    for b, l in zip(args.bams, args.labels):
        if (b, l) not in pairs:
            print(f"{l}: no reads on {args.prefix}, left out of the IsoQuant run", file=sys.stderr)
    os.makedirs(args.outdir, exist_ok=True)
    if args.extended_gtf_out and not args.genedb:
        sys.exit("--extended-gtf-out needs --genedb (IsoQuant only writes an extended annotation then)")
    if not pairs:
        if args.extended_gtf_out:
            open(args.extended_gtf_out, "w").close()
        with open(args.done, "w") as fh:
            fh.write("no sample had reads on this construct; IsoQuant was not run\n")
        return

    exe = shutil.which("isoquant") or shutil.which("isoquant.py")
    if exe is None:
        sys.exit("IsoQuant not found on PATH (looked for isoquant and isoquant.py)")
    cmd = [exe, "--reference", args.reference,
           "--bam", *[b for b, _ in pairs], "--labels", *[l for _, l in pairs],
           "--data_type", "nanopore", "--stranded", "forward",
           "--polya_trimmed", args.polya_trimmed,
           "--report_novel_unspliced", args.report_novel_unspliced,
           "--prefix", args.prefix, "--output", args.outdir, "--threads", str(args.threads), "--force"]
    if args.genedb:
        cmd += ["--genedb", args.genedb]
        if args.complete_genedb:
            cmd += ["--complete_genedb"]
    if args.bam_tags:
        cmd += ["--bam_tags", args.bam_tags]
    if args.model_construction_strategy:
        cmd += ["--model_construction_strategy", args.model_construction_strategy]
    cmd += shlex.split(args.extra_args)
    print("Running: " + " ".join(shlex.quote(x) for x in cmd), file=sys.stderr)
    subprocess.run(cmd, check=True)
    if args.extended_gtf_out:
        src = os.path.join(args.outdir, args.prefix, f"{args.prefix}.extended_annotation.gtf")
        if not os.path.exists(src):
            sys.exit(f"IsoQuant finished but {src} is missing")
        shutil.copy(src, args.extended_gtf_out + ".tmp")
        os.replace(args.extended_gtf_out + ".tmp", args.extended_gtf_out)
    with open(args.done, "w") as fh:
        fh.write(" ".join(shlex.quote(x) for x in cmd) + "\n")


if __name__ == "__main__":
    main()
