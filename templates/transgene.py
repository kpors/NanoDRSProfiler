"""
templates/transgene.py
======================
Stage 2a: discover the isoforms of transgenes whose annotation is incomplete
(`discover_isoforms: yes`). The transgene sequences play the role of
the genome and their `gtf`s the role of the genome annotation.

All transgenes of an experiment are handled together, so transgenes that share parts
(backbone, fluorescent protein, UTRs) do not pick up each other's reads, and endogenous
reads are not forced onto a transgene: every read is aligned once against the genome
plus all transgene sequences (--secondary=no: it goes to its best sequence).
Only primary alignments on transgenes with discovery are kept, and one IsoQuant run builds
the models per transgene sequence from them. Transgenes without discovery are decoys.

transgene_reference TransgeneRef: discovery FASTA + GTF = the transgenes with discovery
                    (scripts/transgene_reference.py discovery)
transgene_align_reference  TransgeneAlignRef: alignment FASTA = genome + all transgenes (decoys too),
                    shared between experiments with the same genome + transgene set
align_transgene     TransgeneAlign_<sample>: spliced dorado aligner alignment of a sample's unaligned BAM
                    to the alignment FASTA of its transgene set; kept: primary alignments on the
                    discovery transgenes it is a discovery sample of; header = discovery FASTA
isoquant_transgene  TransgeneIsoQuant[_<key>]: IsoQuant on the discovery_samples pooled (one run per
                    distinct sample set; all samples = TransgeneIsoQuant), combined FASTA, --genedb
                    combined GTF (scripts/run_isoquant.py: samples without mapped reads are left
                    out; a done file and the extended annotation (empty if no reads) are always
                    written); the extended annotation is then split per transgene
sqanti3_qc_novel    Sqanti3QC_<id>      (unchanged from the custom-transcriptome pipeline)
sqanti3_filter_merge Sqanti3Filter_<id> (unchanged; known transcripts are always kept)
transgene_isoforms  TransgeneIsoforms_<id>: gffread transcript sequences, renamed <id>__<tid>,
                    deduplicated (scripts/transgene_isoforms.py)
"""
import os
import shlex

from gwf import AnonymousTarget


CONDA_HEADER = """
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
"""

# awk helpers shared by the two GTF-filtering steps (unchanged from the
# custom-transcriptome pipeline): pull the transcript_id / gene_id value out
# of a GTF attribute column. Plain string, not an f-string.
AWK_IDS = (
    'function tid(attr) { return match(attr, /transcript_id "[^"]+"/) '
    '? substr(attr, RSTART + 15, RLENGTH - 16) : "" }\n'
    '        function gid(attr) { return match(attr, /gene_id "[^"]+"/) '
    '? substr(attr, RSTART + 9, RLENGTH - 10) : "" }'
)


def transgene_reference(transgenes, transcriptome_fasta, script, out_prefix, conda_env, options):
    """IsoQuant's references of one experiment (scripts/transgene_reference.py discovery):
    fasta + gtf = only the transgenes with discovery and their annotations.
    transgenes: [{'id', 'fasta' (None: in the transcriptome), 'gtf' (None: no annotation), 'discover'}]."""
    disc = [t for t in transgenes if t["discover"]]
    inputs = {"script": script, "fastas": sorted({t["fasta"] for t in disc if t["fasta"]}),
              "gtfs": [t["gtf"] for t in disc]}
    if any(not t["fasta"] for t in disc):
        inputs["transcriptome"] = transcriptome_fasta
    outputs = {"fasta": out_prefix + ".fa", "fai": out_prefix + ".fa.fai", "gtf": out_prefix + ".gtf"}

    args = " ".join(f"--transgene {shlex.quote(t['id'])} {shlex.quote(t['fasta'] or '-')} "
                    f"{shlex.quote(t['gtf'] or '-')} {'yes' if t['discover'] else 'no'}" for t in transgenes)
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {os.path.dirname(out_prefix)}
    python {script} discovery {args} \\
        --transcriptome {shlex.quote(transcriptome_fasta)} \\
        --out-prefix {out_prefix}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def transgene_align_reference(transgenes, transcriptome_fasta, genome_fasta, script, out_fasta, conda_env,
                              options):
    """The alignment reference of the discovery (scripts/transgene_reference.py align): the genome
    FASTA + every transgene sequence (decoys included), so endogenous reads (mature, pre-mRNA,
    intronic, novel isoforms) align spliced to their own locus. Fails when a transgene has the
    name of a genome sequence. workflow.py builds it once per distinct (genome, transgene set)
    and lets experiments with the same set share it."""
    inputs = {"script": script, "genome": genome_fasta,
              "fastas": sorted({t["fasta"] for t in transgenes if t["fasta"]})}
    if any(not t["fasta"] for t in transgenes):
        inputs["transcriptome"] = transcriptome_fasta
    outputs = {"fasta": out_fasta, "fai": out_fasta + ".fai"}

    args = " ".join(f"--transgene {shlex.quote(t['id'])} {shlex.quote(t['fasta'] or '-')}" for t in transgenes)
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {os.path.dirname(out_fasta)}
    python {script} align {args} \\
        --transcriptome {shlex.quote(transcriptome_fasta)} \\
        --genome {shlex.quote(genome_fasta)} \\
        --out {out_fasta}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def align_transgene(sample_name, calls_bam, align_fasta, keep, header_fai, dorado_bin, mm2_opts,
                    conda_env, out_dir, options):
    """Spliced alignment of one sample's basecalls to the genome + the transgenes the sample
    carries with Dorado's built-in minimap2 (--secondary=no: every read goes to its best sequence).
    Kept: primary alignments on the discovery transgenes `keep` (those the sample is a discovery
    sample of). The header's @SQ lines are those of `header_fai`, the discovery-transgene FASTA
    (IsoQuant's reference), so every sample's BAM has the same header even when the samples carry
    different transgenes. Sorted + indexed."""
    unsorted_bam = os.path.join(out_dir, f"{sample_name}.unsorted.bam")
    full_bam = os.path.join(out_dir, f"{sample_name}.all.tmp.bam")
    sorted_bam = os.path.join(out_dir, f"{sample_name}.bam")

    inputs = {"calls_bam": calls_bam, "fasta": align_fasta, "fai": align_fasta + ".fai",
              "header_fai": header_fai}
    outputs = {"bam": sorted_bam, "bai": sorted_bam + ".bai"}

    regions = " ".join(shlex.quote(k) for k in keep)
    threads = options["cores"]
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {out_dir}

    {dorado_bin} aligner {align_fasta} {calls_bam} \\
        -t {threads} \\
        --mm2-opts "{mm2_opts}" \\
        > {unsorted_bam}
    samtools sort -@ {threads} -o {full_bam} {unsorted_bam}
    samtools index {full_bam}
    rm -f {unsorted_bam}

    # primary alignments on this sample's discovery transgenes; @SQ lines = the discovery FASTA's
    samtools view -h -F 2308 {full_bam} {regions} \\
    | awk -F'\\t' -v fai={shlex.quote(header_fai)} '
        /^@SQ/ {{ if (!done) {{ while ((getline line < fai) > 0) {{ split(line, f, "\\t");
                                print "@SQ\\tSN:" f[1] "\\tLN:" f[2] }} done = 1 }} next }}
        {{ print }}' \\
    | samtools sort -@ {threads} -o {sorted_bam}.tmp.bam -
    mv {sorted_bam}.tmp.bam {sorted_bam}
    samtools index {sorted_bam}
    echo "{sample_name}: $(samtools view -c -F 2308 {full_bam}) primary alignments in total, \\
$(samtools view -c {sorted_bam}) on the discovery transgenes ({' '.join(keep)})"
    rm -f {full_bam} {full_bam}.bai
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def isoquant_transgene(transgene_id, sample_names, bams, transgene_fasta, annotation_gtf,
                       run_script, iq, extra_args, polya_tag, conda_env, out_dir, extended_gtf,
                       split, options):
    """IsoQuant on the samples `sample_names` pooled (the transgenes' discovery_samples; workflow.py
    makes one run per distinct set, shared by the transgenes `split` with that set; samples.txt in
    out_dir lists the samples and transgenes of the run), on the
    combined transgene FASTA with the combined annotation as --genedb. IsoQuant
    builds the models per reference sequence, so each transgene's models come from
    the reads aligned to it. Uses scripts/run_isoquant.py: samples whose BAM has no mapped reads are left out, and when no
    sample has reads IsoQuant is not run, the done file is still written and
    `extended_gtf` is an empty file. The extended annotation is then split by
    sequence name: split = {transgene id: its extended GTF}. A transgene without
    reads in any sample gets an EMPTY file (as in the earlier per-transgene runs, where
    IsoQuant was not run for it), not the reference transcripts IsoQuant copies into the
    extended annotation. transgene_id is the IsoQuant prefix.
    `iq` = pipeline.yaml isoform.isoquant (polya_trimmed, report_novel_unspliced,
    model_construction_strategy)."""
    done = os.path.join(out_dir, "isoquant_done.txt")
    samples_txt = os.path.join(out_dir, "samples.txt")

    inputs = {"fasta": transgene_fasta, "gtf": annotation_gtf, "script": run_script,
              "bams": list(bams), "bais": [b + ".bai" for b in bams]}
    outputs = {"done": done, "extended_gtf": extended_gtf, "split": dict(split), "samples": samples_txt}
    bam_list = " ".join(bams)
    split_cmds = "\n".join(
        f"    mkdir -p {os.path.dirname(g)}\n"
        f"    n=0; for b in {bam_list}; do n=$(( n + $(samtools view -c -F 2308 \"$b\" {shlex.quote(t)}) )); done\n"
        f"    if [ \"$n\" -gt 0 ]; then\n"
        f"        awk -F'\\t' -v id={shlex.quote(t)} '!/^#/ && $1 == id' {extended_gtf} > {g}.tmp\n"
        f"    else\n"
        f"        echo \"{t}: no reads in any sample; empty annotation (no isoforms)\" >&2\n"
        f"        : > {g}.tmp\n"
        f"    fi\n"
        f"    mv {g}.tmp {g}"
        for t, g in split.items())

    strategy = iq.get("model_construction_strategy")
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {out_dir} {os.path.dirname(extended_gtf)}
    printf '%s\\n' {" ".join(shlex.quote(s) for s in sample_names)} > {samples_txt}.tmp
    printf '%s\\n' {" ".join(shlex.quote(t) for t in split)} | sed 's/^/# transgene: /' >> {samples_txt}.tmp
    mv {samples_txt}.tmp {samples_txt}

    python {run_script} \\
        --reference {transgene_fasta} --genedb {annotation_gtf} \\
        --bams {" ".join(bams)} --labels {" ".join(shlex.quote(s) for s in sample_names)} \\
        --outdir {out_dir} --prefix {shlex.quote(transgene_id)} --threads {options["cores"]} \\
        --polya-trimmed {shlex.quote(str(iq.get("polya_trimmed", "stranded")))} \\
        --report-novel-unspliced {str(iq.get("report_novel_unspliced", True)).lower()} \\
        {f"--model-construction-strategy {shlex.quote(strategy)}" if strategy else ""} \\
        --bam-tags {shlex.quote(polya_tag)} \\
        --extra-args {shlex.quote(extra_args or "")} \\
        --extended-gtf-out {extended_gtf} \\
        --done {done}

    # one extended annotation per transgene (lines on its sequence)
{split_cmds}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def sqanti3_qc_novel(extended_gtf, annotation_gtf, genome_fasta, sqanti3_qc, conda_env,
                     out_dir, options):
    """Classify IsoQuant's novel transcript models with SQANTI3 QC (unchanged
    from the custom-transcriptome pipeline). Only the novel models are passed
    in -- transcripts whose transcript_id is not in the reference GTF -- so
    known transcripts can never be filtered away in the next step. If IsoQuant
    found no novel models (or had no reads), empty outputs are written and
    SQANTI3 is skipped.

    SQANTI3 < 6 needs --force_id_ignore here to accept IsoQuant's (non-PacBio)
    transcript IDs; 6.x accepts them without it."""
    prefix = "novel"
    novel_gtf = os.path.join(out_dir, f"{prefix}_models.gtf")
    classification = os.path.join(out_dir, f"{prefix}_classification.txt")
    corrected_gtf = os.path.join(out_dir, f"{prefix}_corrected.gtf")

    inputs = {"extended_gtf": extended_gtf, "annotation_gtf": annotation_gtf,
              "genome_fasta": genome_fasta}
    outputs = {"novel_gtf": novel_gtf, "classification": classification,
               "corrected_gtf": corrected_gtf}

    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {out_dir}

    # transcript/exon lines of extended_gtf whose transcript_id is not in annotation_gtf
    awk -F'\\t' '
        {AWK_IDS}
        FNR == NR {{ ref[tid($9)] = 1; next }}
        ($3 == "transcript" || $3 == "exon") && !(tid($9) in ref)
    ' {shlex.quote(annotation_gtf)} {extended_gtf} > {novel_gtf}

    if [ ! -s {novel_gtf} ]; then
        echo "No novel transcript models in {extended_gtf}; skipping SQANTI3 QC" >&2
        : > {classification}
        : > {corrected_gtf}
        exit 0
    fi

    {sqanti3_qc} \\
        --isoforms {novel_gtf} \\
        --refGTF {shlex.quote(annotation_gtf)} \\
        --refFasta {genome_fasta} \\
        --report skip \\
        --cpus {options["cores"]} \\
        -o {prefix} \\
        -d {out_dir}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def sqanti3_filter_merge(classification, corrected_gtf, novel_gtf, extended_gtf,
                         sqanti3_filter, conda_env, out_dir, out_gtf, options):
    """Rules-filter the novel models with SQANTI3 and write the extended
    annotation minus the novel models that failed (unchanged from the
    custom-transcriptome pipeline). Known transcripts are always kept."""
    prefix = "novel"
    filtered_gtf = os.path.join(out_dir, f"{prefix}.filtered.gtf")

    inputs = {"classification": classification, "corrected_gtf": corrected_gtf,
              "novel_gtf": novel_gtf, "extended_gtf": extended_gtf}
    outputs = {"filtered_novel_gtf": filtered_gtf, "gtf": out_gtf}

    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {out_dir} {os.path.dirname(out_gtf)}

    if [ -s {classification} ]; then
        {sqanti3_filter} rules \\
            --sqanti_class {classification} \\
            --filter_gtf {corrected_gtf} \\
            --skip_report \\
            -c {options["cores"]} \\
            -o {prefix} \\
            -d {out_dir}
    else
        : > {filtered_gtf}
    fi

    # drop lines of novel transcripts that are absent from the filtered GTF.
    # extended_gtf is read twice: pass 1 collects the genes that still have a
    # transcript, pass 2 prints, dropping gene lines left without one.
    awk -F'\\t' '
        {AWK_IDS}
        FILENAME == ARGV[1] {{ novel[tid($9)] = 1; next }}
        FILENAME == ARGV[2] {{ kept[tid($9)] = 1; next }}
        FNR == 1 {{ pass++ }}
        {{ t = tid($9); drop = (t in novel) && !(t in kept) }}
        pass == 1 {{ if (t != "" && !drop) genes[gid($9)] = 1; next }}
        !drop && ($3 != "gene" || (gid($9) in genes))
    ' {novel_gtf} {filtered_gtf} {extended_gtf} {extended_gtf} > {out_gtf}.tmp
    mv {out_gtf}.tmp {out_gtf}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def transgene_isoforms(transgene_id, gtf, transgene_fasta, script, conda_env, out_dir, options):
    """Transcript sequences of the (filtered) extended annotation (gffread -w),
    renamed <id>__<transcript_id>; records identical to the original transgene
    sequence or to an earlier record are dropped. Writes <id>_isoforms.fa,
    <id>_isoforms.gtf and <id>_isoforms.tsv (kept / dropped + reason). With an
    empty annotation (IsoQuant had no reads) the FASTA and GTF are empty and
    the TSV has its header only."""
    prefix = os.path.join(out_dir, f"{transgene_id}_isoforms")
    raw_fa = os.path.join(out_dir, f"{transgene_id}_gffread_transcripts.fa")

    inputs = {"gtf": gtf, "fasta": transgene_fasta, "script": script}
    outputs = {"fasta": prefix + ".fa", "gtf": prefix + ".gtf", "tsv": prefix + ".tsv"}

    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {out_dir}

    if [ -s {gtf} ]; then
        gffread -w {raw_fa}.tmp -g {transgene_fasta} {gtf}
    else
        echo "{gtf} is empty (IsoQuant had no reads?): no isoforms" >&2
        : > {raw_fa}.tmp
    fi
    mv {raw_fa}.tmp {raw_fa}

    python {script} \\
        --id {shlex.quote(transgene_id)} \\
        --transgene-fasta {transgene_fasta} \\
        --transcripts {raw_fa} \\
        --gtf {gtf} \\
        --out-prefix {prefix}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
