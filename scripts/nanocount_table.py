#!/usr/bin/env python3
"""Merge per-sample NanoCount tables into two matrices.

  <prefix>_est_count.tsv   transcript_name x sample, NanoCount est_count
  <prefix>_tpm.tsv         transcript_name x sample, NanoCount tpm

Rows are the union of the transcripts in all tables (sorted); a transcript
missing from a sample's table is 0. Columns are the samples in the order given.
Standard library only.
"""
import argparse
import csv
import os
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", nargs=2, action="append", required=True, metavar=("NAME", "TSV"))
    p.add_argument("--out-prefix", required=True)
    return p.parse_args()


def read_nanocount(path):
    """{transcript_name: (est_count, tpm)} of one NanoCount output table."""
    out = {}
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        need = {"transcript_name", "est_count", "tpm"}
        if r.fieldnames is None:
            return out
        missing = need - set(r.fieldnames)
        if missing:
            sys.exit(f"ERROR: {path} lacks column(s) {', '.join(sorted(missing))}; "
                     f"found {', '.join(r.fieldnames)}")
        for row in r:
            out[row["transcript_name"]] = (row["est_count"], row["tpm"])
    return out


def write_matrix(path, names, rows, tables, column):
    with open(path + ".tmp", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["transcript_name"] + names)
        for t in rows:
            w.writerow([t] + [tables[n][t][column] if t in tables[n] else "0" for n in names])
    os.replace(path + ".tmp", path)


def main():
    a = parse_args()
    names = [n for n, _ in a.sample]
    if len(set(names)) != len(names):
        sys.exit("ERROR: sample names must be unique")
    tables = {n: read_nanocount(t) for n, t in a.sample}
    rows = sorted(set().union(*[set(t) for t in tables.values()]))
    write_matrix(a.out_prefix + "_est_count.tsv", names, rows, tables, 0)
    write_matrix(a.out_prefix + "_tpm.tsv", names, rows, tables, 1)
    print(f"{len(rows)} transcripts x {len(names)} samples -> {a.out_prefix}_{{est_count,tpm}}.tsv")


if __name__ == "__main__":
    main()
