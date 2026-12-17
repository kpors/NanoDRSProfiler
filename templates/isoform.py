"""
templates/isoform.py
====================
Stage 6: isoform tables and figures per isoform target (construct or gene).

isoform_group     IsoformGroup_<id>: the target's reference group from the experiment
                  reference .fai (scripts/isoform_reference.py group)
isoform_ref_construct  IsoformRef_<id> (construct): the <id> sequence (construct_reference)
isoform_ref_gene  IsoformRef_<id> (gene): genomic locus on +, named <id>, + lifted <id>.gtf
                  (scripts/isoform_reference.py gene-locus)
extract_reads     IsoExtract_<sample>: reads with their primary alignment in a target's group,
                  group-aware multimapper filter (scripts/extract_construct_reads.py)
realign           IsoRealign_<id>_<sample>: minimap2 splice realignment onto the target sequence
isoquant          IsoQuant_<id>: scripts/run_isoquant.py (--genedb when the target has an annotation)
tables            IsoTables_<id>: scripts/splice_tables.py
plots             IsoPlots_<id>: scripts/plot_splicing.py
"""
import os
import shlex

from gwf import AnonymousTarget


def _q(x):
    return shlex.quote(str(x))


CONDA_HEADER = """
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail
"""


def isoform_group(target_id, target_type, ref_fai, gtf, script, out_txt, conda_env, options):
    """Names of the experiment-reference sequences a target's reads may align
    to, one per line. Computed from the .fai, so it is correct after
    BuildTranscriptome (discovered <id>__* isoforms included)."""
    inputs = {"fai": ref_fai, "script": script}
    if gtf:
        inputs["gtf"] = gtf
    outputs = {"group": out_txt}

    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {os.path.dirname(out_txt)}
    python {script} group --id {_q(target_id)} --type {target_type} --fai {ref_fai} \\
        {f"--gtf {_q(gtf)}" if gtf else ""} --out {out_txt}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def isoform_ref_construct(fasta, construct, out_fa, conda_env, options):
    """Copy one construct sequence out of the experiment reference."""
    tmp_fa = out_fa + ".tmp"
    inputs = {"fasta": fasta}
    outputs = {"fasta": out_fa, "fai": out_fa + ".fai"}

    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {os.path.dirname(out_fa)}
    zcat -f {_q(fasta)} | awk -v id={_q(construct)} '/^>/ {{ split(substr($0, 2), a, /[ \\t]/); keep = (a[1] == id) }} keep' > {tmp_fa}
    if [ ! -s {tmp_fa} ]; then echo "{construct} not found in {fasta}" >&2; exit 1; fi
    mv {tmp_fa} {out_fa}
    rm -f {out_fa}.fai
    samtools faidx {out_fa}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def isoform_ref_gene(gene, genome_fasta, genome_gtf, flank, script, out_prefix, conda_env, options):
    """The gene's locus (gene span +/- flank) from the genome, on the + strand
    (reverse-complemented for - strand genes), named <gene>, and its
    transcripts lifted onto it (<gene>.gtf, the IsoQuant annotation)."""
    inputs = {"genome_fasta": genome_fasta, "genome_gtf": genome_gtf, "script": script}
    outputs = {"fasta": out_prefix + ".fa", "fai": out_prefix + ".fa.fai", "gtf": out_prefix + ".gtf",
               "locus": out_prefix + ".locus.tsv"}

    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {os.path.dirname(out_prefix)}
    python {script} gene-locus --id {_q(gene)} --genome-fasta {_q(genome_fasta)} \\
        --gtf {_q(genome_gtf)} --flank {int(flank)} --out-prefix {out_prefix}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def extract_reads(sample, bam, targets, groups, outdir, script, sel, conda_env, options):
    """One sample, all targets: FASTQ of the reads whose primary alignment is
    on a member of the target's group (group-aware multimapper filter).
    targets: [ids]; groups: {id: group txt}; sel: pipeline.yaml isoform.read_selection."""
    fastqs = [os.path.join(outdir, f"{t}.fastq.gz") for t in targets]
    selection = os.path.join(outdir, "read_selection.tsv")
    inputs = {"bam": bam, "bai": bam + ".bai", "groups": [groups[t] for t in targets], "script": script}
    outputs = {"fastqs": dict(zip(targets, fastqs)), "selection": selection}

    multi = "--drop-multimappers" if sel.get("drop_multimappers", True) else ""
    target_args = " ".join(f"--target {_q(t)} {groups[t]}" for t in targets)
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {outdir}
    python {script} \\
        --bam {bam} --sample {_q(sample)} --outdir {outdir} \\
        {target_args} \\
        --min-mapq {int(sel.get("min_mapq", 1))} {multi} \\
        --keep-tags {" ".join(_q(t) for t in sel.get("keep_tags", []))} \\
        --threads {options["cores"]}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def realign(fastq, ref, bam, minimap2_args, conda_env, options):
    """Spliced realignment of a target's reads onto its sequence (the isoquant
    pipeline's realign; -y copies the tags from the FASTQ comment)."""
    cores = options["cores"]
    tmp_bam = bam + ".tmp.bam"
    inputs = {"fastq": fastq, "ref": ref}
    outputs = {"bam": bam, "bai": bam + ".bai"}

    pipe = (f"minimap2 -a {minimap2_args} -y -Y --secondary=no --MD -t {cores} "
            f"{_q(ref)} {_q(fastq)} | samtools sort -@ 2 -o {_q(tmp_bam)} -")
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {os.path.dirname(bam)}
    bash -o pipefail -c {_q(pipe)}
    mv {tmp_bam} {bam}
    samtools index {bam}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def isoquant(target, ref, gtf, bams, labels, outdir, script, iq, polya_tag, conda_env, options):
    """IsoQuant on all samples of one target. gtf: the target's annotation (passed as --genedb) or None to keep
    the annotation-free behaviour."""
    done = os.path.join(outdir, "isoquant_done.txt")
    strategy = iq.get("model_construction_strategy")
    inputs = {"ref": ref, "bams": list(bams), "bais": [b + ".bai" for b in bams], "script": script}
    if gtf:
        inputs["gtf"] = gtf
    outputs = {"done": done}

    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {outdir}
    python {script} \\
        --reference {ref} --bams {" ".join(bams)} --labels {" ".join(_q(l) for l in labels)} \\
        {f"--genedb {_q(gtf)}" if gtf else ""} \\
        --outdir {outdir} --prefix {_q(target)} --threads {options["cores"]} \\
        --polya-trimmed {_q(iq.get("polya_trimmed", "stranded"))} \\
        --report-novel-unspliced {str(iq.get("report_novel_unspliced", True)).lower()} \\
        {f"--model-construction-strategy {_q(strategy)}" if strategy else ""} \\
        --bam-tags {_q(polya_tag)} \\
        --extra-args {_q(iq.get("extra_args") or "")} \\
        --done {done}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def tables(target, ref, samples, conditions, bams, selections, isoquant_dir, isoquant_done, outdir,
           script, t, conda_env, options, results_dir):
    """Read, junction, splice-pattern and isoform tables (scripts/splice_tables.py); the splice
    patterns are copied to results_dir. t: pipeline.yaml isoform.tables."""
    names = ("reads.tsv.gz", "junctions.tsv", "splice_patterns.tsv", "isoforms.tsv", "isoforms.gtf", "qc.tsv")
    outputs = {n: os.path.join(outdir, f"{target}_{n}") for n in names}
    outputs["result"] = os.path.join(results_dir, f"{target}_splice_patterns.tsv")
    inputs = {"ref": ref, "bams": list(bams), "selections": list(selections), "done": isoquant_done,
              "script": script}

    sample_args = " ".join(f"--sample {_q(s)} {_q(conditions[s])} {b}" for s, b in zip(samples, bams))
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {outdir}
    python {script} \\
        --construct {_q(target)} --reference {ref} {sample_args} \\
        --selection {" ".join(selections)} \\
        --isoquant-dir {isoquant_dir} --outdir {outdir} \\
        --polya-tag {_q(t.get("polya_tag", "pt"))} --min-intron-length {int(t.get("min_intron_length", 20))} \\
        --junction-tolerance {int(t.get("junction_tolerance", 5))} \\
        --min-junction-reads {int(t.get("min_junction_reads", 5))}
    mkdir -p {results_dir}
    cp {_q(outputs["splice_patterns.tsv"])} {_q(outputs["result"])}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def plots(target, samples, conditions, tables_dir, outdir, script, p, min_junction_reads, conda_env, options,
          results_dir):
    """Isoform structures with poly(A) lengths, and the sashimi plot (scripts/plot_splicing.py), as
    results_dir/<target>_isoforms_polya_len.pdf and <target>_sashimi.pdf. p: pipeline.yaml isoform.plots."""
    inputs = {"script": script,
              "tables": [os.path.join(tables_dir, f"{target}_{n}")
                         for n in ("reads.tsv.gz", "junctions.tsv", "isoforms.tsv")]}
    made = {fig: os.path.join(outdir, f"{target}_{fig}.pdf") for fig in ("isoforms", "sashimi")}
    outputs = {"isoforms": os.path.join(results_dir, f"{target}_isoforms_polya_len.pdf"),
               "sashimi": os.path.join(results_dir, f"{target}_sashimi.pdf")}

    sample_args = " ".join(f"--sample {_q(s)} {_q(conditions[s])}" for s in samples)
    spec = CONDA_HEADER.format(conda_env=conda_env) + f"""
    mkdir -p {outdir} {results_dir}
    python {script} \\
        --construct {_q(target)} --tables-dir {tables_dir} {sample_args} --outdir {outdir} \\
        --max-isoforms {int(p.get("max_isoforms", 12))} \\
        --min-isoform-reads {int(p.get("min_isoform_reads", 5))} \\
        --min-junction-reads {int(min_junction_reads)}
    cp {_q(made["isoforms"])} {_q(outputs["isoforms"])}
    cp {_q(made["sashimi"])} {_q(outputs["sashimi"])}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
