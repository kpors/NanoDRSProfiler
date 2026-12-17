#!/usr/bin/env python3
"""Reference helpers for the isoform illustrations (stage 6).

Sub-commands
------------
group       Write the reference group of one isoform target: the names of the
            sequences in the experiment reference (.fai) that its reads may align to.
              construct: <id> plus every <id>__* discovered isoform
              gene:      every reference name whose first '|' field is a transcript_id of
                         the gene in --gtf (compared with and without the version
                         suffix), or whose 6th '|' field is the gene name (GENCODE
                         transcript FASTA header layout)
            Fails with a clear message when the group would be empty.
gene-locus  Cut the gene's genomic locus (gene span +/- --flank) out of the genome
            FASTA, reverse-complemented when the gene is on the - strand, named <id>,
            and lift the gene's GTF lines (gene, transcripts, exons, ...) onto it
            (flipped for the - strand, so everything is on +). Writes <out>.fa (+ .fai),
            <out>.gtf and <out>.locus.tsv.

The gene is the one whose gene_id (with or without version) or gene_name equals
--id. The GTF may be gzipped. gene-locus needs pysam (and an indexed genome FASTA,
plain or bgzipped); group uses the standard library only.
"""
import argparse
import gzip
import os
import re
import sys

ATTR = re.compile(r'(\S+) "([^"]*)"')
VERSION = re.compile(r"\.\d+(_PAR_Y)?$")
COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def strip_version(x):
    return VERSION.sub("", x)


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def attributes(field):
    return dict(ATTR.findall(field))


def find_gene(gtf, gene):
    """All GTF lines of the gene whose gene_id (with/without version) or
    gene_name is `gene`. Returns dict(gene_id, gene_name, chrom, strand, start,
    end, transcripts=set, lines=[fields]); exits when no or several genes match."""
    key = strip_version(gene)
    genes = {}
    with open_text(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            # cheap pre-filter before parsing the attributes
            if gene not in f[8] and key not in f[8]:
                continue
            a = attributes(f[8])
            gid, gname = a.get("gene_id", ""), a.get("gene_name", "")
            if not (gid == gene or strip_version(gid) == key or gname == gene):
                continue
            g = genes.setdefault(gid, {"gene_id": gid, "gene_name": gname, "chrom": f[0], "strand": f[6],
                                       "gene_span": None, "span": [None, None], "transcripts": set(),
                                       "lines": []})
            if f[0] != g["chrom"] or f[6] != g["strand"]:
                sys.exit(f"ERROR: gene {gid} has lines on several chromosomes/strands in {gtf}")
            start, end = int(f[3]), int(f[4])
            if f[2] == "gene":
                g["gene_span"] = (start, end)
            g["span"][0] = start if g["span"][0] is None else min(g["span"][0], start)
            g["span"][1] = end if g["span"][1] is None else max(g["span"][1], end)
            if a.get("transcript_id"):
                g["transcripts"].add(a["transcript_id"])
            g["lines"].append(f)
    if not genes:
        sys.exit(f"ERROR: no gene with gene_id or gene_name {gene!r} in {gtf}")
    if len(genes) > 1:
        desc = ", ".join(f"{g['gene_id']} ({g['chrom']})" for g in genes.values())
        sys.exit(f"ERROR: {gene!r} matches several genes in {gtf}: {desc}. "
                 f"Use the gene_id of the one you want as the isoform target id.")
    g = next(iter(genes.values()))
    g["start"], g["end"] = g["gene_span"] or tuple(g["span"])
    if not g["transcripts"]:
        sys.exit(f"ERROR: gene {g['gene_id']} has no transcripts (transcript_id) in {gtf}")
    return g


def read_fai_names(fai):
    with open(fai) as fh:
        return [line.split("\t", 1)[0] for line in fh if line.strip()]


def construct_group(target, names):
    if target not in names:
        sys.exit(f"ERROR: construct {target!r} is not a sequence of the experiment reference. "
                 f"Check the isoform_targets id against the transgene / transcriptome FASTA names.")
    return [target] + [n for n in names if n.startswith(target + "__")]


def gene_group(gene, names):
    """Reference names that belong to `gene` (dict from find_gene)."""
    tids = gene["transcripts"]
    tids_nov = {strip_version(t) for t in tids}
    out = []
    for n in names:
        fields = n.split("|")
        first = fields[0]
        if first in tids or strip_version(first) in tids_nov:
            out.append(n)
        elif len(fields) >= 6 and gene["gene_name"] and fields[5] == gene["gene_name"]:
            out.append(n)
    return out


def cmd_group(a):
    names = read_fai_names(a.fai)
    if a.type == "construct":
        group = construct_group(a.id, names)
    else:
        if not a.gtf:
            sys.exit("ERROR: gene targets need --gtf (pipeline.yaml genome_gtf)")
        gene = find_gene(a.gtf, a.id)
        group = gene_group(gene, names)
        if not group:
            sys.exit(f"ERROR: gene target {a.id!r} ({gene['gene_id']}, {len(gene['transcripts'])} transcripts "
                     f"in {a.gtf}) has no transcript in the experiment reference {a.fai}. The reference "
                     f"names must start with the transcript_id (GENCODE layout 'ENST...|ENSG...|...|<gene name>|...').")
    with open(a.out + ".tmp", "w") as fh:
        fh.write("\n".join(group) + "\n")
    os.replace(a.out + ".tmp", a.out)
    print(f"{a.type} target {a.id}: {len(group)} reference sequences -> {a.out}")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def locus_bounds(gene, flank, chrom_len):
    """0-based half-open [start0, end) of the gene span +/- flank, clipped to the chromosome."""
    start0 = max(gene["start"] - 1 - flank, 0)
    end = min(gene["end"] + flank, chrom_len)
    return start0, end


def lift(fields, start0, end, strand, new_name):
    """One GTF line (list of 9 fields) in locus coordinates, on the + strand."""
    s, e = int(fields[3]), int(fields[4])
    if strand == "-":
        s, e = end - e + 1, end - s + 1
    else:
        s, e = s - start0, e - start0
    out = list(fields)
    out[0], out[3], out[4], out[6] = new_name, str(s), str(e), "+"
    return out


def lifted_gtf(gene, start0, end, new_name):
    """GTF text: gene line, then per transcript its transcript line and its other
    lines sorted by (new) start."""
    lines = [lift(f, start0, end, gene["strand"], new_name) for f in gene["lines"]]
    gene_lines = [f for f in lines if f[2] == "gene"]
    by_tx = {}
    for f in lines:
        if f[2] == "gene":
            continue
        tid = attributes(f[8]).get("transcript_id", "")
        by_tx.setdefault(tid, []).append(f)
    out = list(gene_lines)
    order = {"transcript": 0}
    for tid in sorted(by_tx, key=lambda t: min(int(f[3]) for f in by_tx[t])):
        out.extend(sorted(by_tx[tid], key=lambda f: (order.get(f[2], 1), int(f[3]), f[2])))
    return "".join("\t".join(f) + "\n" for f in out)


def cmd_gene_locus(a):
    import pysam
    gene = find_gene(a.gtf, a.id)
    fa = pysam.FastaFile(a.genome_fasta)
    if gene["chrom"] not in fa.references:
        sys.exit(f"ERROR: chromosome {gene['chrom']} of {gene['gene_id']} is not in {a.genome_fasta}")
    start0, end = locus_bounds(gene, a.flank, fa.get_reference_length(gene["chrom"]))
    seq = fa.fetch(gene["chrom"], start0, end).upper()
    if gene["strand"] == "-":
        seq = revcomp(seq)
    out_dir = os.path.dirname(os.path.abspath(a.out_prefix))
    os.makedirs(out_dir, exist_ok=True)
    fa_out, gtf_out, tsv_out = a.out_prefix + ".fa", a.out_prefix + ".gtf", a.out_prefix + ".locus.tsv"
    with open(fa_out + ".tmp", "w") as fh:
        fh.write(f">{a.id} {gene['gene_id']} {gene['chrom']}:{start0 + 1}-{end}({gene['strand']})\n")
        fh.write("\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    os.replace(fa_out + ".tmp", fa_out)
    if os.path.exists(fa_out + ".fai"):
        os.remove(fa_out + ".fai")
    pysam.faidx(fa_out)
    with open(gtf_out + ".tmp", "w") as fh:
        fh.write(lifted_gtf(gene, start0, end, a.id))
    os.replace(gtf_out + ".tmp", gtf_out)
    with open(tsv_out + ".tmp", "w") as fh:
        fh.write("id\tgene_id\tgene_name\tchrom\tstart\tend\tstrand\tflank\tlength\tn_transcripts\n")
        fh.write(f"{a.id}\t{gene['gene_id']}\t{gene['gene_name']}\t{gene['chrom']}\t{start0 + 1}\t{end}\t"
                 f"{gene['strand']}\t{a.flank}\t{end - start0}\t{len(gene['transcripts'])}\n")
    os.replace(tsv_out + ".tmp", tsv_out)
    print(f"{a.id}: {gene['gene_id']} {gene['chrom']}:{start0 + 1}-{end} ({gene['strand']}), "
          f"{len(gene['transcripts'])} transcripts -> {fa_out}, {gtf_out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    g = sub.add_parser("group", help="reference group of one isoform target")
    g.add_argument("--id", required=True)
    g.add_argument("--type", required=True, choices=["construct", "gene"])
    g.add_argument("--fai", required=True, help="experiment reference .fai")
    g.add_argument("--gtf", help="genome GTF (gene targets)")
    g.add_argument("--out", required=True)
    g.set_defaults(func=cmd_group)

    loc = sub.add_parser("gene-locus", help="gene locus FASTA + lifted GTF")
    loc.add_argument("--id", required=True)
    loc.add_argument("--genome-fasta", required=True)
    loc.add_argument("--gtf", required=True)
    loc.add_argument("--flank", type=int, default=0)
    loc.add_argument("--out-prefix", required=True)
    loc.set_defaults(func=cmd_gene_locus)

    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
