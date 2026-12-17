#!/usr/bin/env python3
"""Clean-up copies of the reference inputs.

Every reference file the pipeline reads (transcriptome FASTA, transgene FASTA / GTF, genome
FASTA / GTF) is copied by a CleanInput target into <pipeline output_dir>/references/inputs/<key>/
and every later step reads the copy. The user's file is only read.

    clean_inputs.py fasta --in FILE --out CLEANED.fa --expect-fixed yes|no
        CLEANED.fa                 plain (uncompressed) FASTA:
                                   * sequence name (first word of the header): every character outside
                                     [A-Za-z0-9_.|] -> '_'; the rest of the header line (description,
                                     after the first blank) is kept unchanged
                                   * sequence lines: every character outside ACGTUN / acgtun -> 'N'
                                     (A/C/G/T/U/N keep their case, the replacement is always upper-case
                                     'N'); leading/trailing blanks and '\\r' removed
        CLEANED.fa.renamed.tsv     original -> cleaned, only the names that changed
        CLEANED.fa.fixed.tsv       per sequence: number of letters replaced by N (only sequences with > 0)
    clean_inputs.py gtf --in FILE --out CLEANED.gtf
        CLEANED.gtf                plain GTF: column 1 (seqname) and the values of gene_id, transcript_id,
                                   gene_name, transcript_name cleaned with the same rule
        CLEANED.gtf.renamed.tsv    kind (seqname / gene_id / ...), original -> cleaned, only changed names

Errors (exit 1, nothing written): two different names that become the same after cleaning (both
are named); a FASTA line that looks like a header without its '>' (see looks_like_header); text
before the first header; an empty sequence name. `--expect-fixed` is what workflow.py found when
it built the DAG (the file name carries _fixedN only then); if the file now says otherwise it was
changed in between and gwf has to be run again.

Imported by workflow.py and scripts/make_experiments_yaml.py: clean_name(), cleaned_file_name(),
needs_fix() and cached_needs_fix() (the DAG-time scan and its cache), header_names() and
cached_missing_names() (DAG-time check that config names are sequences of the transcriptome). Standard library only.
"""
import argparse
import gzip
import json
import os
import re
import sys

UNSAFE = re.compile(r"[^A-Za-z0-9_.|]")
FASTA_EXTS = (".fa", ".fasta", ".fna", ".ffn", ".frn", ".fas", ".mfa", ".fsa", ".seq")
FIXED_MARK = "_fixedN"
VALID = b"ACGTUNacgtun"
BLANKS = b" \t\r\n"
IUPAC = b"ACGTUNRYKMSWBDHVacgtunrykmswbdhv"
MASK_CHARS = b"Xx-.*0123456789"     # not nucleotides, but sequence-like (unknown, gap, stop, digits) -> N
HEADER_CHARS = re.compile(rb"[_|=:;,()\[\]/\\\"'>]|\S\s+\S")
GTF_KEYS = ("gene_id", "transcript_id", "gene_name", "transcript_name")
GTF_ATTR = re.compile(r'\b(gene_id|transcript_id|gene_name|transcript_name)(\s+)"([^"]*)"')


def clean_name(name):
    """The one cleaning rule (workflow.py, the converter and the clean-up job all use this):
    every character outside [A-Za-z0-9_.|] becomes '_'."""
    return UNSAFE.sub("_", str(name))


def cleaned_file_name(path, fixed):
    """Base name of the cleaned copy: '.gz' dropped (the copy is plain text), the cleaning rule
    applied, and _fixedN before the FASTA extension when letters were replaced by N:
    'GRCh38 (v44).fa.gz' -> 'GRCh38__v44_.fa' or 'GRCh38__v44__fixedN.fa'."""
    base = os.path.basename(path)
    if base.lower().endswith(".gz"):
        base = base[:-3]
    base = clean_name(base)
    if fixed:
        stem, ext = os.path.splitext(base)
        base = stem + FIXED_MARK + ext if ext.lower() in FASTA_EXTS else base + FIXED_MARK
    return base


def open_bin(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rb") if magic == b"\x1f\x8b" else open(path, "rb")


def needs_fix(path, chunk=1 << 24):
    """True when a sequence line of the FASTA has a character outside ACGTUN (any case, blanks
    ignored), i.e. when the cleaned copy gets the _fixedN marker. Reads the file in 16 MB blocks
    and stops at the first such character; header lines are skipped."""
    header = re.compile(rb"^>[^\n]*\n", re.M)
    rest = b""
    with open_bin(path) as fh:
        while True:
            data = fh.read(chunk)
            if not data:
                break
            data = rest + data
            cut = data.rfind(b"\n")
            if cut < 0:
                rest = data
                continue
            block, rest = data[:cut + 1], data[cut + 1:]
            if b">" in block:
                block = header.sub(b"", block)
            if block.translate(None, VALID + BLANKS):
                return True
    if rest and not rest.startswith(b">"):
        return bool(rest.translate(None, VALID + BLANKS))
    return False


def cached_needs_fix(path, cache_file):
    """needs_fix(path), cached in cache_file (JSON) keyed by the absolute path and checked against
    the file's size and mtime: a 3 GB genome is scanned once, not on every gwf command. Returns
    (fixed, scanned_now)."""
    src = os.path.abspath(path)
    st = os.stat(src)
    try:
        with open(cache_file) as fh:
            cache = json.load(fh)
    except (OSError, ValueError):
        cache = {}
    entry = cache.get(src)
    if entry and entry.get("size") == st.st_size and entry.get("mtime_ns") == st.st_mtime_ns:
        return bool(entry["fixed"]), False
    fixed = needs_fix(src)
    cache[src] = {"size": st.st_size, "mtime_ns": st.st_mtime_ns, "fixed": fixed}
    os.makedirs(os.path.dirname(os.path.abspath(cache_file)), exist_ok=True)
    tmp = f"{cache_file}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(cache, fh, indent=1, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, cache_file)
    return fixed, True


def header_names(path):
    """Cleaned sequence names (clean_name of the first header word) of a FASTA (plain or .gz)."""
    with open_bin(path) as fh:
        for line in fh:
            if line.startswith(b">"):
                words = line[1:].decode("utf-8", "replace").split(None, 1)
                if words:
                    yield clean_name(words[0])


def cached_missing_names(path, names, cache_file):
    """The names of `names` (cleaned) that are not sequence names of the FASTA `path` (as cleaned by
    the clean-up). Answers are cached in cache_file (JSON) per absolute path and checked against size
    and mtime, so the headers are read again only for a changed file or a name not asked before
    (workflow.py checks mod_transcript_positions transcripts and construct targets with it)."""
    src = os.path.abspath(path)
    st = os.stat(src)
    try:
        with open(cache_file) as fh:
            cache = json.load(fh)
    except (OSError, ValueError):
        cache = {}
    entry = cache.get(src)
    if not (entry and entry.get("size") == st.st_size and entry.get("mtime_ns") == st.st_mtime_ns):
        entry = {"size": st.st_size, "mtime_ns": st.st_mtime_ns, "names": {}}
    known = entry["names"]
    ask = [n for n in dict.fromkeys(names) if n not in known]
    if ask:
        found = set()
        wanted = set(ask)
        for n in header_names(src):
            if n in wanted:
                found.add(n)
                if found == wanted:
                    break
        for n in ask:
            known[n] = n in found
        cache[src] = entry
        os.makedirs(os.path.dirname(os.path.abspath(cache_file)), exist_ok=True)
        tmp = f"{cache_file}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(cache, fh, indent=1, sort_keys=True)
            fh.write("\n")
        os.replace(tmp, cache_file)
    return {n for n in names if not known[n]}


def looks_like_header(seq):
    """A sequence line (bytes, blanks stripped) that is probably a header that lost its '>':
    * it has a character typical of names / descriptions (_ | = : ; , ( ) [ ] / \\ " ' >) or blanks
      between words, or
    * it has a letter that is no nucleotide code at all (not ACGTUN, not an IUPAC code
      R Y K M S W B D H V, not X: so E F I J L O P Q Z), and such letters together with the other
      non-nucleotide characters (X, '-', '.', '*', digits) make up at least half of the line:
      'JAK2', 'Flag', 'ENST00000381652.4'.
    Lines of nucleotides with IUPAC codes, X, gaps ('-', '.'), '*' or digits, however many, are
    sequence: those characters are replaced by N (e.g. 'ACGTXXXXXXXX', 'XXXX', 'AC------GT',
    'ACGT12345678')."""
    if HEADER_CHARS.search(seq):
        return True
    non_nt = seq.translate(None, IUPAC)                  # everything that becomes N
    name_letters = len(non_nt.translate(None, MASK_CHARS))
    return name_letters >= 1 and 2 * len(non_nt) >= len(seq)


class Collisions:
    """cleaned name -> original name, per kind; error when two originals give one cleaned name."""

    def __init__(self, path):
        self.path = path
        self.seen = {}
        self.renamed = []          # (kind, original, cleaned), first occurrence only

    def add(self, kind, original, where):
        cleaned = clean_name(original)
        key = (kind, cleaned)
        other = self.seen.get(key)
        if other is None:
            self.seen[key] = original
            if cleaned != original:
                self.renamed.append((kind, original, cleaned))
        elif other != original:
            sys.exit(f"ERROR: {self.path}: {kind} names {other!r} and {original!r} ({where}) both become "
                     f"{cleaned!r} after replacing characters outside [A-Za-z0-9_.|] with '_'. Rename one of "
                     f"them in the input file (the pipeline never changes your file).")
        return cleaned


def write_renamed(path, renamed, with_kind):
    with open(path, "w") as fh:
        fh.write(("kind\t" if with_kind else "") + "original\tcleaned\n")
        for kind, orig, cleaned in renamed:
            fh.write((f"{kind}\t" if with_kind else "") + f"{orig}\t{cleaned}\n")


def cmd_fasta(a):
    names = Collisions(a.inp)
    fixed = {}                  # cleaned name -> letters replaced by N
    n_seq = n_bad_total = 0
    current = None
    tmp = a.out + ".tmp"
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    trans = bytes(c if bytes([c]) in VALID else ord("N") for c in range(256))
    try:
        with open_bin(a.inp) as fi, open(tmp, "wb") as fo:
            for n, line in enumerate(fi, 1):
                if line.startswith(b">"):
                    text = line[1:].decode("utf-8", "replace").rstrip("\r\n")
                    words = text.split(None, 1)
                    if not words:
                        sys.exit(f"ERROR: {a.inp} line {n}: empty sequence name")
                    name = names.add("sequence", words[0], f"line {n}")
                    if name in fixed:
                        sys.exit(f"ERROR: {a.inp}: sequence name {words[0]!r} occurs more than once (line {n})")
                    fixed[name] = 0
                    current = name
                    n_seq += 1
                    rest = (" " + words[1]) if len(words) > 1 else ""
                    fo.write(f">{name}{rest}\n".encode())
                    continue
                seq = line.strip(BLANKS)
                if not seq:
                    continue
                if current is None:
                    sys.exit(f"ERROR: {a.inp} line {n}: sequence before the first '>' header "
                             f"({seq[:60].decode('utf-8', 'replace')!r})")
                bad = len(seq.translate(None, VALID))
                if bad:
                    if looks_like_header(seq):
                        sys.exit(f"ERROR: {a.inp} line {n} looks like a FASTA header without its '>': "
                                 f"{seq[:80].decode('utf-8', 'replace')!r}. Fix the input file (the pipeline "
                                 f"replaces single non-nucleotide letters by N, but not whole lines).")
                    seq = seq.translate(trans)
                    fixed[current] += bad
                    n_bad_total += bad
                fo.write(seq + b"\n")
    except SystemExit:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    expect = a.expect_fixed == "yes"
    if (n_bad_total > 0) != expect:
        os.remove(tmp)
        sys.exit(f"ERROR: {a.inp} changed since gwf built the workflow (letters to replace by N: "
                 f"{'yes' if n_bad_total else 'no'}, expected {a.expect_fixed}); run gwf again so the "
                 f"cleaned file name ({FIXED_MARK} marker) is right.")
    write_renamed(a.out + ".renamed.tsv", names.renamed, with_kind=False)
    with open(a.out + ".fixed.tsv", "w") as fh:
        fh.write("sequence\treplaced_by_N\n")
        for name, k in fixed.items():
            if k:
                fh.write(f"{name}\t{k}\n")
    os.replace(tmp, a.out)
    n_fixed = sum(1 for k in fixed.values() if k)
    print(f"clean-up {a.inp} -> {a.out}")
    print(f"  {n_seq} sequences; {len(names.renamed)} names changed (see {a.out}.renamed.tsv)")
    print(f"  {n_bad_total} letters replaced by N in {n_fixed} sequences (see {a.out}.fixed.tsv)")
    for name, k in sorted(fixed.items(), key=lambda x: -x[1])[:10]:
        if k:
            print(f"    {name}: {k}")
    if n_fixed > 10:
        print(f"    ... and {n_fixed - 10} more")


def cmd_gtf(a):
    names = Collisions(a.inp)
    tmp = a.out + ".tmp"
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    n_lines = 0
    try:
        with open_bin(a.inp) as fi, open(tmp, "w") as fo:
            for n, raw in enumerate(fi, 1):
                line = raw.decode("utf-8", "replace").rstrip("\r\n")
                if line.startswith("#") or not line.strip():
                    fo.write(line + "\n")
                    continue
                f = line.split("\t")
                if len(f) < 9:
                    sys.exit(f"ERROR: {a.inp} line {n}: not a GTF line (9 tab-separated columns)")
                f[0] = names.add("seqname", f[0], f"line {n}")
                f[8] = GTF_ATTR.sub(lambda m: f'{m.group(1)}{m.group(2)}"'
                                              f'{names.add(m.group(1), m.group(3), f"line {n}")}"', f[8])
                fo.write("\t".join(f) + "\n")
                n_lines += 1
    except SystemExit:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    write_renamed(a.out + ".renamed.tsv", names.renamed, with_kind=True)
    os.replace(tmp, a.out)
    by_kind = {}
    for kind, _, _ in names.renamed:
        by_kind[kind] = by_kind.get(kind, 0) + 1
    print(f"clean-up {a.inp} -> {a.out}: {n_lines} lines; names changed: " +
          (", ".join(f"{k} {v}" for k, v in by_kind.items()) or "none") + f" (see {a.out}.renamed.tsv)")


def read_renamed(fasta):
    """{cleaned: original} from <fasta>.renamed.tsv (written next to every cleaned FASTA); {} if absent."""
    out = {}
    try:
        with open(fasta + ".renamed.tsv") as fh:
            next(fh, None)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2:
                    out[f[-1]] = f[-2]
    except OSError:
        pass
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    fa = sub.add_parser("fasta")
    fa.add_argument("--in", dest="inp", required=True)
    fa.add_argument("--out", required=True)
    fa.add_argument("--expect-fixed", choices=("yes", "no"), required=True)
    fa.set_defaults(func=cmd_fasta)
    g = sub.add_parser("gtf")
    g.add_argument("--in", dest="inp", required=True)
    g.add_argument("--out", required=True)
    g.set_defaults(func=cmd_gtf)
    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
