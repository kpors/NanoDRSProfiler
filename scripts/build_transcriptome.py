#!/usr/bin/env python3
"""Build the experiment reference: transcriptome + transgenes + discovered isoforms.

Output (written to --out; the gwf template renames it when this succeeds):
  1. the transcriptome FASTA, every line unchanged (plain or .gz input),
  2. every record of the transgene FASTAs whose name is not in the transcriptome,
  3. every record of the discovered-isoform FASTAs.
With --only-ids (experiments whose samples carry different transgenes) only those records of the
transgene FASTAs are added (each must be there).

The transcriptome and transgene FASTAs are the cleaned copies (scripts/clean_inputs.py):
names cleaned, letters outside ACGTUN already replaced by N, headers that lost their '>' already
rejected there. Checks (any failure -> exit 1):
  * concatenation is newline-safe (each line is written with its own newline),
  * every non-header line holds only ACGTUN (case-insensitive); after the clean-up this only
    fails on a damaged discovered-isoform FASTA,
  * no sequence name (first word of the header) occurs twice.
And for the transgenes:
  * a transgene record whose name is already in the transcriptome is skipped when
    the sequences are identical (so the transgene stays in exactly once), and is
    an error when they differ; it is also an error when the two names were different
    before the clean-up (e.g. 'Flag-1' in the transgene FASTA, 'Flag_1' in the transcriptome:
    <FASTA>.renamed.tsv next to each cleaned copy has the original names),
  * every --required-ids name (transgenes listed without their own FASTA) must be
    in the transcriptome.

Standard library only.
"""
import argparse
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from clean_inputs import read_renamed  # noqa: E402

BAD = re.compile(r"[^ACGTUNacgtun]")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--transcriptome", required=True)
    p.add_argument("--transgenes", nargs="*", default=[])
    p.add_argument("--isoforms", nargs="*", default=[])
    p.add_argument("--required-ids", nargs="*", default=[])
    p.add_argument("--only-ids", nargs="*", default=None,
                   help="add only these records of the transgene FASTAs (per-sample transgene sets); "
                        "each must be found")
    p.add_argument("--out", required=True)
    return p.parse_args()


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path)


def name_of(header):
    return header[1:].strip().split()[0] if header[1:].strip() else ""


def read_records(path):
    """[(name, header_line, [sequence lines])] of a small FASTA."""
    records = []
    with open_text(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if line.startswith(">"):
                records.append((name_of(line), line, []))
            elif not records:
                if line.strip():
                    sys.exit(f"ERROR: {path} line {n}: sequence before the first '>' header")
            else:
                records[-1][2].append(line)
    return records


def norm(seq_lines):
    return "".join(seq_lines).replace("\r", "").upper().replace("U", "T")


class Writer:
    def __init__(self, path):
        self.fh = open(path, "w")
        self.names = {}       # name -> source file
        self.bad = []         # (file, line number, line) of non-sequence lines

    def header(self, line, source):
        name = name_of(line)
        if not name:
            sys.exit(f"ERROR: empty sequence name in {source}: {line!r}")
        if name in self.names:
            first = read_renamed(self.names[name]).get(name, name)
            second = read_renamed(source).get(name, name)
            why = (f"; the original names {first!r} and {second!r} both become {name!r} after the clean-up "
                   f"(characters outside [A-Za-z0-9_.|] -> '_'), rename one of them" if first != second else "")
            sys.exit(f"ERROR: sequence name {name!r} occurs more than once "
                     f"({self.names[name]} and {source}){why}")
        self.names[name] = source
        self.fh.write(line + "\n")

    def seq(self, line, source, n):
        if BAD.search(line.rstrip("\r")) and len(self.bad) < 5:
            self.bad.append((source, n, line[:80]))
        self.fh.write(line + "\n")


def main():
    a = parse_args()
    transgenes = [(f, read_records(f)) for f in a.transgenes]
    if a.only_ids is not None:
        only = set(a.only_ids)
        transgenes = [(f, [r for r in recs if r[0] in only]) for f, recs in transgenes]
        found_ids = {r[0] for _, recs in transgenes for r in recs} | set(a.required_ids)
        lost = sorted(only - found_ids)
        if lost:
            sys.exit(f"ERROR: transgene(s) {', '.join(lost)} not found in the transgene FASTAs "
                     f"{', '.join(a.transgenes)} (the sequence name must be the transgene id)")
    wanted = {name for _, recs in transgenes for name, _, _ in recs}
    found = {}   # transgene name -> normalised sequence in the transcriptome

    w = Writer(a.out)
    current = None
    n_tx = 0
    with open_text(a.transcriptome) as fh:
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if line.startswith(">"):
                w.header(line, a.transcriptome)
                n_tx += 1
                current = name_of(line)
                if current in wanted:
                    found[current] = []
            else:
                w.seq(line, a.transcriptome, n)
                if current in found:
                    found[current].append(line)
    print(f"transcriptome {a.transcriptome}: {n_tx} sequences")

    tx_orig = read_renamed(a.transcriptome)
    for path, recs in transgenes:
        added = 0
        tg_orig = read_renamed(path)
        for name, header, seq in recs:
            if name in found and tg_orig.get(name, name) != tx_orig.get(name, name):
                sys.exit(f"ERROR: transgene {tg_orig.get(name, name)!r} from {path} and transcriptome sequence "
                         f"{tx_orig.get(name, name)!r} from {a.transcriptome} both become {name!r} after the "
                         f"clean-up (characters outside [A-Za-z0-9_.|] -> '_'). Rename one of them.")
            if name in found:
                if norm(found[name]) != norm(seq):
                    sys.exit(f"ERROR: transgene {name!r} from {path} is already in {a.transcriptome} "
                             f"with a DIFFERENT sequence. Rename one of them or leave out `fasta:`.")
                print(f"transgene {name} ({path}) is already in the transcriptome (identical sequence); "
                      f"not added again")
                continue
            w.header(header, path)
            for i, line in enumerate(seq, 1):
                w.seq(line, path, i)
            added += 1
        print(f"transgene FASTA {path}: {added} of {len(recs)} sequences added")

    for name in a.required_ids:
        if name not in w.names:
            sys.exit(f"ERROR: transgene {name!r} has no `fasta:` in experiments.yaml and is not in "
                     f"{a.transcriptome}. Give its FASTA file or check the id.")

    for path in a.isoforms:
        recs = read_records(path)
        for name, header, seq in recs:
            w.header(header, path)
            for i, line in enumerate(seq, 1):
                w.seq(line, path, i)
        print(f"isoform FASTA {path}: {len(recs)} sequences added")

    w.fh.close()
    if w.bad:
        msg = "\n  ".join(f"{f} line {n}: {l}" for f, n, l in w.bad)
        sys.exit(f"ERROR: non-sequence lines in the reference (header missing '>'? letters outside ACGTUN?):\n  {msg}")
    print(f"reference: {len(w.names)} sequences -> {a.out}")


if __name__ == "__main__":
    main()
