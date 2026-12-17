"""
templates/round2.py
===================
Second basecalling round. Round 1 (stage 1) basecalls every read with Dorado's
default modified-base threshold (0.05) and is used for the reference, alignment,
NanoCount and the isoform stage. Low-probability calls are left out of MM/ML there, so
the modification figures miss reads. Round 2 re-basecalls only the reads that round 1
put on a mod_transcript_positions transcript, with --modified-bases-threshold 0, so
every read carries a probability at every position. All modification outputs (modkit /
zoom plot, Uncalled4, signature figures, sites summary) read only round-2 BAMs.

round2_read_ids    R2ReadIds_<sample>: pod5 read ids of the round-1 primary alignments on the
                   sample's position transcripts (a split read gives its parent id, `pi` tag)
round2_pod5        R2Pod5_<sample>: `pod5 filter` of the sample's raw pod5 files to those reads
                   -> round2/<sample>/pod5/<exp>_<sample>.round2.pod5 (one small file)
(basecall.dorado_basecall_chunk with modified_bases_threshold=0)   R2Basecall_<sample>
(align.dorado_align)                                              R2Align_<sample>
round2_filter      R2Filter_<sample>: primary mapped reads on the position transcripts
                   -> bam_round2/<exp>_<sample>_merged_filtered.bam (same file name as round 1,
                   another folder, so modkit / zoom-plot naming is unchanged)
"""
import os
import shlex

from gwf import AnonymousTarget


def _bed_snippet(fasta_file, transcripts, out_bed):
    """Shell lines writing a BED with the whole `transcripts` (lengths from <fasta>.fai)."""
    keep = shlex.quote(' '.join(transcripts))
    return f"""
    fai={shlex.quote(fasta_file)}.fai
    [ -s "$fai" ] || {{ echo "missing $fai" >&2; exit 1; }}
    awk -v keep={keep} 'BEGIN{{n=split(keep,a," "); for(i=1;i<=n;i++) k[a[i]]=1}} ($1 in k){{print $1"\\t0\\t"$2}}' "$fai" > {out_bed}
    [ "$(wc -l < {out_bed})" -eq {len(transcripts)} ] || {{ echo "not all transcripts found in $fai: {' '.join(transcripts)}" >&2; exit 1; }}
"""


def round2_read_ids(bam_in, ref_fasta, transcripts, ids_out, conda_env, options):
    """Read ids of the primary alignments (bam_in is the round-1 Filter BAM) on `transcripts`.
    Dorado gives the pieces of a split read new ids and the parent's id in the `pi` tag; the
    pod5 files only hold the parent, so that id is written. One id per line, unique."""
    out_dir = os.path.dirname(ids_out)
    bed = ids_out + '.bed'
    inputs = {'bam': bam_in, 'fai': ref_fasta + '.fai'}
    outputs = {'ids': ids_out}
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
    mkdir -p {out_dir}
{_bed_snippet(ref_fasta, transcripts, bed)}
    samtools view -F 2308 -L {bed} {bam_in} \\
        | awk -F '\\t' '{{id=$1; for(i=12;i<=NF;i++) if(substr($i,1,5)=="pi:Z:"){{id=substr($i,6)}} print id}}' \\
        | sort -u > {ids_out}.tmp
    mv {ids_out}.tmp {ids_out}
    echo "round-1 reads on {' '.join(transcripts)}: $(samtools view -c -F 2308 -L {bed} {bam_in}); pod5 read ids: $(wc -l < {ids_out})"
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def round2_pod5(pod5_files, ids, pod5_out, conda_env, options):
    """Copy the listed reads out of the sample's raw pod5 files into one pod5 file. Each id
    must be found (a missing id means the BAM and pod5 files do not belong together)."""
    out_dir = os.path.dirname(pod5_out)
    inputs = {'pod5': list(pod5_files), 'ids': ids}
    outputs = {'pod5': pod5_out}
    files = ' '.join(shlex.quote(f) for f in pod5_files)
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
    mkdir -p {out_dir}
    rm -f {pod5_out}.tmp.pod5
    if [ ! -s {ids} ]; then echo "no reads selected for round 2 ({ids} is empty)" >&2; exit 1; fi

    pod5 filter {files} \\
        --ids {ids} \\
        --output {pod5_out}.tmp.pod5 \\
        --threads {options["cores"]}

    n_ids=$(wc -l < {ids})
    n_out=$(pod5 view {pod5_out}.tmp.pod5 --ids --no-header | sort -u | wc -l)
    if [ "$n_ids" -ne "$n_out" ]; then
        echo "pod5 filter wrote $n_out reads, $n_ids were asked for" >&2
        exit 1
    fi
    mv {pod5_out}.tmp.pod5 {pod5_out}
    echo "round-2 pod5: $n_out reads"
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def round2_filter(bam_in, ref_fasta, transcripts, bam_out, exclude_flags, conda_env, options):
    """Primary mapped round-2 alignments on `transcripts` (the reads were chosen for those, but
    Dorado may split a read again and a piece can land elsewhere). Tags (MM/ML, mv, pt) are kept."""
    out_dir = os.path.dirname(bam_out)
    bed = bam_out + '.transcripts.bed'
    inputs = {'bam': bam_in, 'fai': ref_fasta + '.fai'}
    outputs = {'bam': bam_out, 'bai': bam_out + '.bai'}
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
    mkdir -p {out_dir}
{_bed_snippet(ref_fasta, transcripts, bed)}
    samtools view -@ {options["cores"]} -b -F {exclude_flags} -L {bed} -o {bam_out}.tmp.bam {bam_in}
    mv {bam_out}.tmp.bam {bam_out}
    samtools index {bam_out}
    echo "round-2 records in:  $(samtools view -c {bam_in})"
    echo "round-2 reads out:   $(samtools view -c {bam_out})"
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
