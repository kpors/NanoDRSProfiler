"""
templates/modkit.py
===================
modkit pileups on each sample's round-2 BAM, and the coverage / modification figure per
position transcript.

pileup       PileupM6A_<sample> (m6A) and Pileup2O_<sample> (2'-O-methyl A/C/G/U), only over the
             sample's position transcripts, with the fixed call threshold modkit.filter_threshold
zoom_plot    ZoomPlot_<transcript>: scripts/compare_experiments_target_zooms.py
"""
import os
import shlex

from gwf import AnonymousTarget

ASSAYS = {'m6a': 'm6A', '2o': '2OmeC 2OmeA 2OmeG 2OmeU'}


def pileup(assay, bam, fasta_file, transcripts, output_dir, filter_threshold, conda_env, options):
    """modkit pileup of one assay ('m6a' or '2o') over whole `transcripts` (lengths from <fasta>.fai).
    A read counts at a position when its most likely call (canonical or modified) has probability
    >= filter_threshold. Output: <output_dir>/<bam name>_pileup_<assay>.bed (the zoom plot reads
    experiment and sample from that name)."""
    out_bed = os.path.join(output_dir, os.path.basename(bam).replace('.bam', f'_pileup_{assay}.bed'))
    include = out_bed + '.include.bed'
    keep = shlex.quote(' '.join(transcripts))
    inputs = [bam, fasta_file + '.fai']
    outputs = [out_bed]
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
    mkdir -p {output_dir}

    fai={fasta_file}.fai
    awk -v keep={keep} 'BEGIN{{n=split(keep,a," "); for(i=1;i<=n;i++) k[a[i]]=1}} ($1 in k){{print $1"\\t0\\t"$2}}' "$fai" > {include}
    [ "$(wc -l < {include})" -eq {len(transcripts)} ] || {{ echo "not all transcripts found in $fai: {' '.join(transcripts)}" >&2; exit 1; }}

    rm -f {out_bed}.tmp
    modkit pileup {bam} {out_bed}.tmp \\
        --modified-bases {ASSAYS[assay]} \\
        --reference {fasta_file} \\
        --include-bed {include} \\
        --filter-threshold {filter_threshold}
    mv {out_bed}.tmp {out_bed}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def zoom_plot(plot_script, experiment, bed_files, targets_json, out_pdf,
              min_coverage, site_filter, zoom_window, conda_env, options, ref_fastas=None):
    """One PDF for one transcript: an m6A and a 2'-O-methyl page, each with the samples that carry
    the transcript overlaid, coverage, and one zoom panel per position in mod_transcript_positions."""
    ref_fastas = ref_fastas or {}
    inputs = {"plot_script": plot_script, "targets": targets_json, "beds": list(bed_files),
              "refs": sorted(set(ref_fastas.values()))}
    outputs = {"pdf": out_pdf}

    ref_args = "".join(f" \\\n        --ref {shlex.quote(f'{s}={f}')}" for s, f in sorted(ref_fastas.items()))
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {os.path.dirname(out_pdf)}

    python {plot_script} \\
        --experiment {experiment} \\
        --beds {" ".join(bed_files)} \\
        --targets-json {targets_json} \\
        --out-pdf {shlex.quote(out_pdf)} \\
        --min-coverage {min_coverage} \\
        --site-filter {site_filter} \\
        --zoom-window {zoom_window}{ref_args}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
