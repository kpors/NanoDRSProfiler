"""
templates/inputs.py
===================
Stage 1b: clean-up copies of the reference inputs (scripts/clean_inputs.py).

clean_fasta   CleanInput_<name>_<key>: <output_dir>/references/inputs/<key>/<cleaned name>[_fixedN].fa
              (+ .fai, .renamed.tsv, .fixed.tsv, source.txt): sequence names with characters outside
              [A-Za-z0-9_.|] -> '_', sequence letters outside ACGTUN -> N
clean_gtf     CleanInput_<name>_<key>: <output_dir>/references/inputs/<key>/<cleaned name>.gtf
              (+ .renamed.tsv, source.txt): seqname, gene_id, transcript_id, gene_name,
              transcript_name cleaned with the same rule

The user's file is only read. Every path is shell-quoted in the job scripts: the cleaned names keep '|'
(and '.'), which the shell would otherwise read as a pipe. workflow.py makes one target per input file (shared by every
experiment that uses the file); <key> is a hash of the file's absolute path.
"""
import os
import shlex

from gwf import AnonymousTarget

CONDA_HEADER = """
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
"""


def clean_fasta(src, out, expect_fixed, script, conda_env, options):
    """Cleaned copy of one FASTA. expect_fixed: workflow.py's DAG-time scan found letters to
    replace (then the name carries _fixedN); the job fails if the file says otherwise."""
    out_dir = os.path.dirname(out)
    source = os.path.join(out_dir, "source.txt")
    inputs = {"src": src, "script": script}
    outputs = {"fasta": out, "fai": out + ".fai", "renamed": out + ".renamed.tsv",
               "fixed": out + ".fixed.tsv", "source": source}
    q = shlex.quote
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {q(out_dir)}
    python {q(script)} fasta --in {q(src)} --out {q(out)} --expect-fixed {"yes" if expect_fixed else "no"}
    rm -f {q(out + ".fai")}
    samtools faidx {q(out)}
    printf '%s\\n' {q(src)} > {q(source)}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def clean_gtf(src, out, script, conda_env, options):
    """Cleaned copy of one GTF (same name rule as the FASTAs, so seqnames keep matching)."""
    out_dir = os.path.dirname(out)
    source = os.path.join(out_dir, "source.txt")
    inputs = {"src": src, "script": script}
    outputs = {"gtf": out, "renamed": out + ".renamed.tsv", "source": source}
    q = shlex.quote
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {q(out_dir)}
    python {q(script)} gtf --in {q(src)} --out {q(out)}
    printf '%s\\n' {q(src)} > {q(source)}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
