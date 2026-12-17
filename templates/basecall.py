"""
templates/basecall.py
=====================
Stage 1: basecalling per run on the raw pod5 files, in parallel GPU jobs,
without a reference (alignment is stage 3). Barcoded runs are split per
sample on the BAM, not on the pod5 files.

split_pod5_by_size      one pod5 file larger than dorado.max_pod5_bytes -> N parts
                        (scripts/pod5_split_tools.py split-size)
dorado_basecall_chunk   dorado basecaller on one pod5 part, or a group of small pod5 files
                        -> unaligned BAM with moves, modified bases and poly(A) estimates
merge_basecalls         samtools cat of a run's chunk BAMs into <run>.unaligned.bam
split_bam_by_ids        one barcode sample's reads (WarpDemuX plan map.tsv) from the run BAM
"""
import os
import shlex

from gwf import AnonymousTarget


def split_pod5_by_size(pod5_file, file_id, n_parts, out_dir, max_bytes, safety_fraction,
                       tools_script, conda_env, options):
    """Split one large pod5 file into exactly `n_parts` files of about equal
    size, <file_id>_part001.pod5 ... (n_parts is computed by workflow.py from
    the file size, so the part names are known when the DAG is built). The
    sub-command checks that every read is written exactly once and that no
    part is larger than max_bytes."""
    parts = [os.path.join(out_dir, f"{file_id}_part{k:03d}.pod5") for k in range(1, n_parts + 1)]
    manifest = os.path.join(out_dir, f"{file_id}.manifest.tsv")

    inputs = {"pod5": pod5_file}
    outputs = {"parts": parts, "manifest": manifest}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
    export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${{LD_LIBRARY_PATH:-}}"

    mkdir -p {out_dir}

    python {tools_script} split-size \\
        --pod5 {shlex.quote(pod5_file)} \\
        --n-parts {n_parts} \\
        --prefix {shlex.quote(file_id)} \\
        --out-dir {out_dir} \\
        --max-bytes {max_bytes} \\
        --safety-fraction {safety_fraction} \\
        --threads {options["cores"]} \\
        --manifest {manifest}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def dorado_basecall_chunk(run, chunk_id, pod5_files, dorado_bin, model, modified_bases,
                          conda_env, out_bam, options, modified_bases_threshold=None):
    """Basecall one chunk (one pod5 part, or a group of whole pod5 files) of a
    run without a reference. Emits the move table (needed by Uncalled4),
    modified-base calls (MM/ML) and poly(A) estimates (pt). A one-file chunk is
    given to Dorado directly; a larger chunk is symlinked into its own folder
    first (numbered, so files with the same name in different sub-folders
    cannot clash).

    modified_bases_threshold: Dorado's --modified-bases-threshold; calls below it are
    left out of MM/ML. Round 1 uses dorado.modified_bases_threshold (0.05 = Dorado's default),
    round 2 (templates/round2.py) uses 0, so every read has a call at every base."""
    out_dir = os.path.dirname(out_bam)
    link_dir = os.path.join(out_dir, f"{run}.{chunk_id}.pod5_links")

    inputs = {"pod5": list(pod5_files)}
    outputs = {"bam": out_bam}

    if len(pod5_files) == 1:
        data = shlex.quote(pod5_files[0])
        links = f"    rm -rf {shlex.quote(link_dir)}"
    else:
        data = shlex.quote(link_dir)
        links = f"    rm -rf {shlex.quote(link_dir)}\n    mkdir -p {shlex.quote(link_dir)}\n" + "\n".join(
            f"    ln -s {shlex.quote(f)} {shlex.quote(os.path.join(link_dir, f'{i:05d}_' + os.path.basename(f)))}"
            for i, f in enumerate(pod5_files)
        )
    mods = " ".join(modified_bases)
    threshold = ("" if modified_bases_threshold is None
                 else f" \\\n        --modified-bases-threshold {modified_bases_threshold}")

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}
{links}

    {dorado_bin} basecaller {model} {data} \\
        --recursive \\
        --trim adapters \\
        --estimate-poly-a \\
        --emit-moves \\
        --modified-bases {mods}{threshold} \\
        > {out_bam}.tmp

    mv {out_bam}.tmp {out_bam}
    rm -rf {shlex.quote(link_dir)}
    echo "{run} {chunk_id}: $(samtools view -c {out_bam}) records"
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def merge_basecalls(bams, bam_out, conda_env, options):
    """Concatenate a run's unaligned chunk BAMs (samtools cat: no sorting is
    needed for unaligned reads). The job fails unless the merged BAM holds as
    many records as the chunk BAMs together."""
    out_dir = os.path.dirname(bam_out)

    inputs = {"bams": list(bams)}
    outputs = {"bam": bam_out}

    bam_list = " ".join(shlex.quote(b) for b in bams)
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}
    samtools cat -o {bam_out}.tmp {bam_list}

    n_in=0
    for b in {bam_list}; do n_in=$(( n_in + $(samtools view -c -@ {options["cores"]} "$b") )); done
    n_out=$(samtools view -c -@ {options["cores"]} {bam_out}.tmp)
    if [ "$n_in" -ne "$n_out" ]; then
        echo "merged BAM has $n_out records, the {len(bams)} chunk BAMs $n_in" >&2
        exit 1
    fi
    mv {bam_out}.tmp {bam_out}
    echo "merged {len(bams)} chunk BAMs: $n_out records"
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def split_bam_by_ids(bam_in, map_tsv, bam_out, script, conda_env, options):
    """Write one barcode sample's reads from the run's unaligned BAM. The read
    ids are the `read_id` column of the WarpDemuX plan's <sample>.map.tsv. A
    read is kept if its id, or its parent id (`pi` tag of reads Dorado split),
    is in that list."""
    out_dir = os.path.dirname(bam_out)

    inputs = {"bam": bam_in, "map": map_tsv, "script": script}
    outputs = {"bam": bam_out}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}
    python {script} \\
        --bam {bam_in} \\
        --ids {map_tsv} \\
        --out {bam_out}.tmp \\
        --threads {options["cores"]}
    mv {bam_out}.tmp {bam_out}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
