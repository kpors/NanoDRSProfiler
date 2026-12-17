"""
templates/reference.py
======================
Stage 2: the experiment's reference transcriptome.

build_transcriptome   <out>/reference/<exp>_transcriptome.fa (+ .fai): the full
                      transcriptome FASTA (its cleaned copy, CleanInput) + transgene FASTAs
                      (cleaned copies) not already in it +
                      the discovered transgene isoforms (scripts/build_transcriptome.py)
"""
import os
import shlex

from gwf import AnonymousTarget


def build_transcriptome(transcriptome_fasta, transgene_fastas, isoform_fastas, required_ids,
                        script, out_fasta, conda_env, options, only_ids=None):
    """Concatenate (newline-safe) the transcriptome FASTA, every transgene
    FASTA whose sequences are not already in it, and the discovered isoform
    FASTAs. Fails on non-sequence lines, on a sequence name occurring twice, on
    a transgene whose name is in the transcriptome with a different sequence or
    with a different original name (before the clean-up, <fasta>.renamed.tsv),
    and when a transgene listed without `fasta` (`required_ids`) is not in the
    transcriptome. The user's original files are only read (CleanInput copies them).
    only_ids (experiments whose samples carry different transgenes): only these records of
    the transgene FASTAs are added, so a FASTA holding several constructs adds just the set's."""
    out_dir = os.path.dirname(out_fasta)

    inputs = {"transcriptome": transcriptome_fasta, "transgenes": list(transgene_fastas),
              "isoforms": list(isoform_fastas), "script": script}
    outputs = {"fasta": out_fasta, "fai": out_fasta + ".fai"}

    tg = " ".join(shlex.quote(f) for f in transgene_fastas)
    iso = " ".join(shlex.quote(f) for f in isoform_fastas)
    req = " ".join(shlex.quote(i) for i in required_ids)
    only = " ".join(shlex.quote(i) for i in only_ids or [])
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}
    python {script} \\
        --transcriptome {shlex.quote(transcriptome_fasta)} \\
        {f"--transgenes {tg}" if tg else ""} \\
        {f"--isoforms {iso}" if iso else ""} \\
        {f"--required-ids {req}" if req else ""} \\
        --out {out_fasta}.tmp{f" --only-ids {only}" if only_ids is not None else ""}

    mv {out_fasta}.tmp {out_fasta}
    rm -f {out_fasta}.fai
    samtools faidx {out_fasta}
    echo "reference: $(wc -l < {out_fasta}.fai) sequences"
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
