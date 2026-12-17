#!/usr/bin/env python3
"""References for the transgene isoform discovery (stage 2a).

    transgene_reference.py discovery --transgene ID FASTA GTF DISCOVER [...] --transcriptome FA --out-prefix P
        P.fa (+ .fai)  only the transgenes with DISCOVER = yes (IsoQuant's reference)
        P.gtf          their annotations together (IsoQuant's --genedb)

    transgene_reference.py align --transgene ID FASTA [...] --transcriptome FA --genome GENOME --out FA
        FA (+ .fai)    the alignment reference: the genome FASTA (plain or .gz), every line copied
                       newline-safe, plus every transgene sequence (decoys included). Endogenous reads
                       (mature, pre-mRNA, intronic, novel isoforms) align spliced to their own locus.

FASTA '-' takes the transgene sequence from --transcriptome (by name); GTF '-' means no annotation
(only allowed without discovery).

Checks (exit with a message naming the transgene): a sequence occurs exactly once in its FASTA;
every GTF line lies on its own transgene's sequence (column 1 = ID); a transcript_id / gene_id
does not occur in two transgene GTFs; (align) no transgene has the name of a genome sequence.
Standard library + pysam (faidx).
"""
import argparse
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from clean_inputs import read_renamed  # noqa: E402

ATTR = re.compile(r'(transcript_id|gene_id) "([^"]+)"')


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def name_of(header):
    words = header[1:].split()
    return words[0] if words else ""


def fetch(path, wanted):
    """{name: sequence} for the names in `wanted` (each must occur once in `path`)."""
    found, current = {}, None
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                name = name_of(line)
                current = name if name in wanted else None
                if current is not None:
                    if name in found:
                        sys.exit(f"ERROR: transgene {name} occurs more than once in {path}")
                    found[name] = []
            elif current is not None:
                found[current].append(line.strip())
    missing = [n for n in wanted if n not in found]
    if missing:
        sys.exit(f"ERROR: transgene(s) {', '.join(sorted(missing))} not found in {path} "
                 f"(the sequence name must be the first word of the FASTA header)")
    return {n: "".join(s) for n, s in found.items()}


def sequences(transgenes, transcriptome):
    """{id: sequence}; FASTA '-' = from the transcriptome."""
    by_file = {}
    for t in transgenes:
        src = t[1] if t[1] != "-" else transcriptome
        if not src:
            sys.exit(f"ERROR: transgene {t[0]} has no FASTA and no --transcriptome was given")
        by_file.setdefault(src, []).append(t[0])
    seqs = {}
    for src, names in by_file.items():
        seqs.update(fetch(src, set(names)))
    return seqs


def combined_gtf(transgenes):
    """GTF text of the discovery transgenes, after the checks."""
    owner, out = {}, []
    for tid, _, gtf, discover in transgenes:
        if not discover:
            continue
        if gtf == "-":
            sys.exit(f"ERROR: transgene {tid} has discovery but no GTF")
        with open_text(gtf) as fh:
            for n, line in enumerate(fh, 1):
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9:
                    sys.exit(f"ERROR: {gtf} line {n}: not a GTF line (9 tab-separated columns)")
                if f[0] != tid:
                    sys.exit(f"ERROR: transgene {tid}: {gtf} line {n} is on sequence {f[0]!r}; the annotation "
                             f"must be on the transgene sequence named {tid}")
                for kind, value in ATTR.findall(f[8]):
                    other = owner.setdefault((kind, value), tid)
                    if other != tid:
                        sys.exit(f"ERROR: {kind} {value!r} occurs in the GTFs of transgenes {other} and {tid}; "
                                 f"give them different ids (they are merged into one IsoQuant annotation)")
                out.append("\t".join(f) + "\n")
    return "".join(out)


def write_fasta(fh, name, seq):
    fh.write(f">{name}\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")


def faidx(path):
    import pysam
    if os.path.exists(path + ".fai"):
        os.remove(path + ".fai")
    pysam.faidx(path)


def check_ids(ids):
    if len(set(ids)) != len(ids):
        sys.exit("ERROR: a transgene id is given twice")


def cmd_discovery(a):
    tgs = [(t[0], t[1], t[2], t[3].lower() in ("yes", "true", "1")) for t in a.transgene]
    check_ids([t[0] for t in tgs])
    gtf_text = combined_gtf(tgs)
    disc = [t for t in tgs if t[3]]
    seqs = sequences(disc, a.transcriptome)
    fa, gtf = a.out_prefix + ".fa", a.out_prefix + ".gtf"
    os.makedirs(os.path.dirname(os.path.abspath(fa)), exist_ok=True)
    with open(fa + ".tmp", "w") as fh:
        for t in disc:
            write_fasta(fh, t[0], seqs[t[0]])
    with open(gtf + ".tmp", "w") as fh:
        fh.write(gtf_text)
    os.replace(fa + ".tmp", fa)
    faidx(fa)
    os.replace(gtf + ".tmp", gtf)
    print(f"discovery: {len(disc)} transgene(s) -> {fa}, {gtf}")


def cmd_align(a):
    ids = [t[0] for t in a.transgene]
    check_ids(ids)
    seqs = sequences([(t[0], t[1]) for t in a.transgene], a.transcriptome)
    wanted = set(ids)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    n_genome = 0
    with open_text(a.genome) as fi, open(a.out + ".tmp", "w") as fo:
        for line in fi:
            line = line.rstrip("\n")
            if line.startswith(">"):
                n_genome += 1
                name = name_of(line)
                if name in wanted:
                    fo.close()
                    os.remove(a.out + ".tmp")
                    g_orig = read_renamed(a.genome).get(name, name)
                    src = dict(a.transgene)[name]
                    t_orig = read_renamed(src if src != "-" else a.transcriptome).get(name, name)
                    both = (f" (genome {g_orig!r}, transgene {t_orig!r}; both become {name!r} after the clean-up, "
                            f"characters outside [A-Za-z0-9_.|] -> '_')" if g_orig != t_orig else "")
                    sys.exit(f"ERROR: transgene {name} has the name of a sequence of the genome {a.genome}{both}; "
                             f"rename the transgene (its FASTA header, GTF column 1 and experiments.yaml id)")
            fo.write(line + "\n")          # newline-safe copy, also when the last line has no newline
        for tid in ids:
            write_fasta(fo, tid, seqs[tid])
    os.replace(a.out + ".tmp", a.out)
    faidx(a.out)
    print(f"alignment reference: {n_genome} genome sequences + {len(ids)} transgenes ({', '.join(ids)}) -> {a.out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("discovery")
    d.add_argument("--transgene", nargs=4, action="append", required=True, metavar=("ID", "FASTA", "GTF", "DISCOVER"))
    d.add_argument("--transcriptome", default=None)
    d.add_argument("--out-prefix", required=True)
    d.set_defaults(func=cmd_discovery)
    al = sub.add_parser("align")
    al.add_argument("--transgene", nargs=2, action="append", required=True, metavar=("ID", "FASTA"))
    al.add_argument("--transcriptome", default=None)
    al.add_argument("--genome", required=True)
    al.add_argument("--out", required=True)
    al.set_defaults(func=cmd_align)
    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
