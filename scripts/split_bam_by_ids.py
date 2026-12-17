#!/usr/bin/env python3
"""Write the reads of one barcode sample from a run's (unaligned) BAM.

--ids is a table with a `read_id` column (the WarpDemuX plan's <sample>.map.tsv;
any extra columns are ignored) or a plain list of read ids, one per line.

A record is kept when its read id is in the list, or when its `pi` tag (parent
read id, set by Dorado on reads it split) is. Dorado's read ids are the pod5 read
ids for all other reads. All tags are copied unchanged.
"""
import argparse
import sys

import pysam


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bam", required=True)
    p.add_argument("--ids", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=1)
    return p.parse_args()


def read_ids(path):
    ids = set()
    with open(path) as fh:
        first = fh.readline().rstrip("\n").split("\t")
        col = first.index("read_id") if "read_id" in first else None
        if col is None:   # no header: plain list, first column
            col = 0
            if first[0]:
                ids.add(first[0])
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > col and f[col]:
                ids.add(f[col])
    return ids


def split(bam_path, ids, out_path, threads=1):
    """Write the selected records; return (n_in, n_kept, n_kept_by_parent, set of ids seen)."""
    n_in = n_kept = n_parent = 0
    seen = set()
    with pysam.AlignmentFile(bam_path, "rb", check_sq=False, threads=threads) as bam, \
            pysam.AlignmentFile(out_path, "wb", template=bam, threads=threads) as out:
        for r in bam.fetch(until_eof=True):
            n_in += 1
            name = r.query_name
            if name in ids:
                keep = name
            else:
                parent = r.get_tag("pi") if r.has_tag("pi") else None
                keep = parent if parent in ids else None
                if keep is not None:
                    n_parent += 1
            if keep is not None:
                out.write(r)
                n_kept += 1
                seen.add(keep)
    return n_in, n_kept, n_parent, seen


def main():
    a = parse_args()
    ids = read_ids(a.ids)
    n_in, n_kept, n_parent, seen = split(a.bam, ids, a.out, a.threads)
    print(f"{a.ids}: {len(ids)} read ids; {a.bam}: {n_in} records, {n_kept} written "
          f"({n_parent} via the pi tag of split reads); {len(ids) - len(seen)} listed ids not in the BAM "
          f"(e.g. reads Dorado could not basecall)", file=sys.stderr)


if __name__ == "__main__":
    main()
