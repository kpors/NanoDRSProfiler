#!/usr/bin/env python3
"""Rename and deduplicate the discovered isoforms of one transgene.

Input: gffread -w transcript sequences of the transgene's (filtered) extended
annotation, the transgene FASTA and that annotation.

Every record is renamed to <id>__<transcript_id>. A record is dropped when its
sequence is identical to the original transgene sequence (it is already in the
reference) or to an earlier record (same sequence, different model). Outputs:

  <prefix>.fa    kept isoform sequences (added to the experiment reference)
  <prefix>.gtf   GTF lines (transcript/exon, on the transgene) of the kept isoforms,
                 with an extra `reference_name "<id>__<transcript_id>";` attribute
  <prefix>.tsv   one row per record: new name, IsoQuant transcript id, length,
                 status (kept / dropped) and reason

An empty transcript FASTA gives an empty .fa and .gtf and a header-only .tsv.
Standard library only.
"""
import argparse
import os
import re
import sys

TID = re.compile(r'transcript_id "([^"]+)"')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--id", required=True, help="transgene sequence name")
    p.add_argument("--transgene-fasta", required=True)
    p.add_argument("--transcripts", required=True, help="gffread -w output")
    p.add_argument("--gtf", required=True, help="annotation the transcripts were made from")
    p.add_argument("--out-prefix", required=True)
    return p.parse_args()


def read_fasta(path):
    """[(name, sequence)], name = first word of the header."""
    out = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                out.append([line[1:].split()[0], []])
            elif out:
                out[-1][1].append(line.strip())
    return [(n, "".join(s)) for n, s in out]


def norm(seq):
    return seq.upper().replace("U", "T")


def write_atomic(path, text):
    with open(path + ".tmp", "w") as fh:
        fh.write(text)
    os.replace(path + ".tmp", path)


def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def dedup(transgene_id, transgene_seq, records):
    """[(new_name, tid, length, status, reason, seq)] for gffread records."""
    original = norm(transgene_seq)
    seen = {}            # normalised sequence -> first kept/new name
    names = set()
    rows = []
    for tid, seq in records:
        new = f"{transgene_id}__{tid}"
        s = norm(seq)
        if new in names:
            sys.exit(f"ERROR: transcript id {tid} occurs twice in the transcript FASTA")
        names.add(new)
        if not s:
            rows.append((new, tid, 0, "dropped", "empty sequence", seq))
        elif s == original:
            rows.append((new, tid, len(s), "dropped", f"identical to the original {transgene_id} sequence", seq))
        elif s in seen:
            rows.append((new, tid, len(s), "dropped", f"identical to {seen[s]}", seq))
        else:
            seen[s] = new
            rows.append((new, tid, len(s), "kept", "", seq))
    return rows


def main():
    a = parse_args()
    tg = [s for n, s in read_fasta(a.transgene_fasta) if n == a.id]
    if len(tg) != 1:
        sys.exit(f"ERROR: expected exactly one sequence named {a.id} in {a.transgene_fasta}, found {len(tg)}")
    records = read_fasta(a.transcripts)
    rows = dedup(a.id, tg[0], records)

    fa = "".join(f">{new}\n{wrap(seq)}\n" for new, _, _, status, _, seq in rows if status == "kept")
    kept = {tid: new for new, tid, _, status, _, _ in rows if status == "kept"}
    gtf_lines = []
    if os.path.getsize(a.gtf) if os.path.exists(a.gtf) else 0:
        with open(a.gtf) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] not in ("transcript", "exon"):
                    continue
                m = TID.search(f[8])
                if m and m.group(1) in kept:
                    f[8] = f[8].rstrip() + ("" if f[8].rstrip().endswith(";") else ";") + \
                        f' reference_name "{kept[m.group(1)]}";'
                    gtf_lines.append("\t".join(f) + "\n")
    tsv = "new_name\tisoquant_transcript_id\tlength\tstatus\treason\n" + "".join(
        f"{new}\t{tid}\t{length}\t{status}\t{reason}\n" for new, tid, length, status, reason, _ in rows)

    write_atomic(a.out_prefix + ".fa", fa)
    write_atomic(a.out_prefix + ".gtf", "".join(gtf_lines))
    write_atomic(a.out_prefix + ".tsv", tsv)
    n_kept = sum(1 for r in rows if r[3] == "kept")
    print(f"{a.id}: {len(rows)} transcripts, {n_kept} kept as new reference sequences, "
          f"{len(rows) - n_kept} dropped")


if __name__ == "__main__":
    main()
