#!/usr/bin/env python3
"""Write the Excel sample sheet template config/experiments_template.xlsx.

    python scripts/make_samplesheet_template.py [--out config/experiments_template.xlsx]

One sheet per table (runs, experiments, samples, transgenes, mod_positions,
isoform_targets, uncalled4_comparisons), each with a header row, filled example
rows and a comment on every column header, plus an `instructions` sheet. Fill it in
and convert it with scripts/make_experiments_yaml.py. The sheet layout (SHEETS) is
shared with that script. The example rows are the commented example of
config/experiments.yaml: two runs, two experiments (pod5 sub-folders per sample,
and barcodes shared between the experiments). Needs openpyxl.
"""
import argparse
import os

CLEANED_NAMES = ("Characters other than letters, digits, _ . | (e.g. - ( ) or blanks) may be written as in the "
                 "file: the pipeline replaces them with _ here and in its cleaned copies of the reference files alike.")

# sheet -> [(column, required, meaning, example shown in the column comment)]
#   required: 'yes', 'no', or a condition in words
SHEETS = {
    "runs": [
        ("run", "yes", "Run name, one row per sequencing run. Letters, digits, _ - . only. Used in "
                       "<output_dir>/temp/runs/<run>/ and in the run-level target names.", "run1"),
        ("pod5_dir", "yes", "The run's folder. Each sample's pod5 files are in it, or in a sub-folder of it "
                            "(pod5_subdir in the samples sheet).", "/data/nanopore/run1"),
        ("warpdemux_model", "if a sample of this run has a barcode", "WarpDemuX model name (one per run).",
         "WDX12_rna004_v0_4_4"),
    ],
    "experiments": [
        ("experiment", "yes", "Experiment name, unique. Results go to <output_dir>/results/<experiment>/ and every "
                              "gwf target name starts with it. Not 'runs' or 'references', and not starting with 'Run_'.",
         "exp_1"),
        ("transcriptome_fasta", "yes", "Full transcriptome FASTA (plain or .gz), e.g. GENCODE transcripts. "
                                       "It is never modified.", "/data/reference/gencode.v46.transcripts.fa"),
        ("uncalled4_window", "no", "nt on each side of every position for Uncalled4; blank = the default in "
                                   "pipeline.yaml.", 15),
    ],
    "samples": [
        ("experiment", "yes", "Experiment name from the experiments sheet.", "exp_1"),
        ("sample", "yes", "Sample name, unique within the experiment (letters, digits, _ - .). Used as given "
                          "everywhere (output names <exp>_<sample>_..., Uncalled4 comparisons). The same name in two "
                          "experiments means two different samples.", "lipo"),
        ("run", "yes", "The run, from the runs sheet.", "run1"),
        ("pod5_subdir", "no", "Sub-folder of the run's pod5_dir with this sample's pod5 files, relative to pod5_dir "
                              "and possibly nested (e.g. exp_1_folder/lipo_pod5_folder). Blank = the whole pod5_dir. "
                              "Several samples with barcodes can share one pod5_subdir. The pod5_subdirs of one run "
                              "may not overlap.", "exp_1_folder/lipo_pod5_folder"),
        ("barcode", "no", "WarpDemuX barcode (WDX_bc<number>, e.g. WDX_bc03) when several samples share the folder. "
                          "Blank = the whole folder is this sample. A folder is either barcoded or one sample. The "
                          "same folder + barcode may be in several experiments (e.g. a shared control), also under "
                          "different sample names, but only once per experiment.", "WDX_bc03"),
        ("condition", "no", "Label used to group samples in the isoform plots (e.g. control, treated). "
                            "Blank = the sample name.", "control"),
    ],
    "transgenes": [
        ("experiment", "yes", "Experiment name from the experiments sheet.", "exp_1"),
        ("id", "yes", "Sequence name of the transgene (the FASTA header, first word). " + CLEANED_NAMES,
         "Flag_V617F_mClover3"),
        ("fasta", "no", "FASTA with the transgene sequence. Blank if the sequence is already in "
                        "transcriptome_fasta.", "/data/reference/Flag_V617F_mClover3.fa"),
        ("gtf", "if discover_isoforms = yes", "Annotation of the transgene (on its own sequence). Needed to "
                                              "discover isoforms; also used by the isoform plots.",
         "/data/reference/Flag_V617F_mClover3.gtf"),
        ("samples", "no", "The samples of this experiment that carry the transgene, comma-separated (e.g. each "
                          "cell line has its own construct). Only their references contain it, so reads of a sample "
                          "are not shared with constructs it does not carry. Blank = all samples. Needs the "
                          "transgene's own fasta.", "stx422, jak2_v617f"),
        ("discover_isoforms", "no", "yes = the annotation is incomplete: discover the transgene's isoforms "
                                    "and add them to the reference. Blank = no.", "yes"),
        ("discovery_samples", "no", "Only with discover_isoforms = yes: the samples (of this experiment, "
                                    "comma-separated) whose reads are used to discover the transgene's isoforms, "
                                    "e.g. only the samples that express it. Must be among the transgene's samples. "
                                    "Blank = the transgene's samples (all samples when samples is blank).",
         "jak2_v617f"),
    ],
    "mod_positions": [
        ("experiment", "yes", "Experiment name from the experiments sheet.", "exp_1"),
        ("transcript", "yes", "Reference sequence name (as in the FASTA header, first word). " + CLEANED_NAMES,
         "Flag_V617F_mClover3"),
        ("position", "yes", "1-based position on that transcript (whole number).", 314),
        ("name", "no", "Name of the site, shown in the plot titles.", "V617F methylation site"),
    ],
    "isoform_targets": [
        ("experiment", "yes", "Experiment name from the experiments sheet.", "exp_1"),
        ("id", "yes", "construct: a sequence name in the experiment reference (e.g. the transgene id). "
                      "gene: gene_name or gene_id in pipeline.yaml genome_gtf. " + CLEANED_NAMES,
         "Flag_V617F_mClover3"),
        ("type", "yes", "construct or gene.", "construct"),
    ],
    "uncalled4_comparisons": [
        ("experiment", "yes", "Experiment name from the experiments sheet.", "exp_1"),
        ("control", "no", "Sample name of the control; must be a sample of this experiment. Blank (with tests "
                          "filled) = no comparison: each test sample gets the signature_v2 figure on its own.", "lipo"),
        ("tests", "no", "Sample names compared with the control, comma-separated. Blank = no comparison: the "
                       "control sample gets the signature_v2 figure on its own (one sample, no p-values).",
         "stx422"),
    ],
}

JAK2_201 = ("ENST00000381652.4|ENSG00000096968.14|OTTHUMG00000019490.2|OTTHUMT00000051609.1|"
            "JAK2-201|JAK2|7023|protein_coding|")
SNORD = "AUG269_pAAVS1-Nst-CAG-GFP_snoRDarray1_6xMS2_LpA"
GENCODE = "/data/reference/gencode.v46.transcripts.fa"
REFS = "/data/reference"

# example rows (they are data: overwrite or delete them). Run STX422 is barcoded and shared by
# both experiments (barcode WDX_bc03 = the common control); run lipo is unbarcoded.
EXAMPLE_ROWS = {
    "runs": [
        ("run1", "/data/nanopore/run1", ""),
        ("run2", "/data/nanopore/run2", "WDX12_rna004_v0_4_4"),
    ],
    "experiments": [
        ("exp_1", GENCODE, 15),
        ("exp_2", GENCODE, ""),
    ],
    "samples": [
        ("exp_1", "lipo", "run1", "exp_1_folder/lipo_pod5_folder", "", "control"),
        ("exp_1", "stx422", "run1", "exp_1_folder/stx422_pod5_folder", "", "treated"),
        ("exp_1", "ctrl", "run2", "", "WDX_bc03", "control"),
        ("exp_1", "jak2_v617f", "run2", "", "WDX_bc04", "treated"),
        ("exp_2", "lipo", "run1", "exp_2_folder/lipo_pod5_folder", "", "control"),
        ("exp_2", "stx322", "run1", "exp_2_folder/stx322_pod5_folder", "", "treated"),
        ("exp_2", "snord_ctrl", "run2", "", "WDX_bc03", "control"),
        ("exp_2", "snoRD_array_wt", "run2", "", "WDX_bc05", "treated"),
    ],
    "transgenes": [
        ("exp_1", "Flag_V617F_mClover3", f"{REFS}/Flag_V617F_mClover3.fa", f"{REFS}/Flag_V617F_mClover3.gtf",
         "stx422, jak2_v617f", "yes", "jak2_v617f"),
        ("exp_2", SNORD, f"{REFS}/{SNORD}.fa", "", "", "no", ""),
    ],
    "mod_positions": [
        ("exp_1", "Flag_V617F_mClover3", 314, "V617F methylation site"),
        ("exp_1", JAK2_201, 2317, "V617F methylation site"),
        ("exp_2", SNORD, 1985, "28S rRNA methylation site"),
        ("exp_2", SNORD, 2017, "U2 snRNA methylation site"),
    ],
    "isoform_targets": [
        ("exp_1", "Flag_V617F_mClover3", "construct"),
        ("exp_1", "JAK2", "gene"),
        ("exp_2", SNORD, "construct"),
    ],
    "uncalled4_comparisons": [
        ("exp_1", "lipo", "stx422"),
        ("exp_1", "ctrl", "jak2_v617f"),
        ("exp_2", "lipo", "stx322"),
        ("exp_2", "snord_ctrl", "snoRD_array_wt"),
    ],
}

DROPDOWNS = {("transgenes", "discover_isoforms"): "yes,no",
             ("isoform_targets", "type"): "construct,gene"}

INSTRUCTIONS = [
    "How to use this sample sheet (NanoDRSProfiler)",
    "",
    "1. Fill one sheet per table. Row 1 is the header: do not rename or remove columns.",
    "2. The rows under the header are DATA. The template comes with an example (two runs, two experiments): "
    "overwrite or delete those rows. Rows whose first cell starts with # are ignored.",
    "3. runs: one row per run (its folder pod5_dir, and the WarpDemuX model if any of its samples has a barcode).",
    "4. experiments: one row per experiment. Every "
    "row of the other sheets names its experiment in the `experiment` column.",
    "5. samples: one row per sample of an experiment: its name, the run, the pod5_subdir (the sub-folder of the "
    "run's pod5_dir with its pod5 files; blank = the whole pod5_dir) and the barcode (blank = the whole folder).",
    "6. Convert: python scripts/make_experiments_yaml.py --xlsx <this file> --out config/experiments.yaml "
    "--check-paths   (add --force to overwrite an existing experiments.yaml)",
    "7. Then run `gwf status` on the cluster to check the DAG.",
    "",
    "The model: a run is one sequencing run on one flow cell. A run holds one or more experiments, each in its "
    "own pod5 sub-folders and/or with its own barcodes. An experiment holds one or more samples: a sample is a "
    "pod5 sub-folder, or one barcode in it. Each pod5 sub-folder is basecalled (and demultiplexed) only once, "
    "however many experiments use it. The same sample name in two experiments means two different samples.",
    "",
    "Example 1, one experiment per run, samples by barcode (the pod5 files are directly in pod5_dir):",
    "    samples: exp1 | wt | run3 |  | WDX_bc01            exp1 | mut | run3 |  | WDX_bc02",
    "Example 2, two experiments in one run, each in its own folders (pod5_dir/exp_1_folder/lipo_pod5_folder, ...):",
    "    samples: exp_1 | lipo | run1 | exp_1_folder/lipo_pod5_folder |     exp_1 | stx422 | run1 | exp_1_folder/stx422_pod5_folder |",
    "             exp_2 | lipo | run1 | exp_2_folder/lipo_pod5_folder |     exp_2 | stx322 | run1 | exp_2_folder/stx322_pod5_folder |",
    "Example 3, two experiments sharing barcodes of one folder; the shared control may have a different name in each:",
    "    samples: exp_1 | ctrl | run2 |  | WDX_bc03           exp_2 | snord_ctrl | run2 |  | WDX_bc03",
    "             exp_1 | jak2_v617f | run2 |  | WDX_bc04     exp_2 | snoRD_array_wt | run2 |  | WDX_bc05",
    "",
    "Names: sample, run and experiment names may only contain letters, digits, _ - . (checked, never "
    "changed). Sequence, transcript and gene names (transgene id, mod_positions transcript, isoform target id) "
    "may be written as in the FASTA / GTF files: the pipeline works on cleaned copies of the reference files in "
    "which every character other than letters, digits, _ . | becomes _, and cleans these names the same way.",
    "",
    "Rules: within an experiment a sample name, a whole pod5_subdir, or a pod5_subdir + barcode appears once; a "
    "pod5_subdir is either barcoded or one sample; the pod5_subdirs of one run may not overlap (e.g. the whole "
    "pod5_dir and a sub-folder of it), because their pod5 files would be counted twice.",
    "",
    "Hover over a column header to see its comment. The table below lists every column.",
    "",
]


def build(path):
    from openpyxl import Workbook
    from openpyxl.comments import Comment
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.worksheet.datavalidation import DataValidation

    wb = Workbook()
    ws = wb.active
    ws.title = "instructions"
    for line in INSTRUCTIONS:
        ws.append([line])
    ws["A1"].font = Font(bold=True, size=13)
    header = ["sheet", "column", "required", "meaning", "example"]
    ws.append(header)
    hdr_row = ws.max_row
    for c in ws[hdr_row]:
        c.font = Font(bold=True)
    for sheet, cols in SHEETS.items():
        for col, req, meaning, example in cols:
            ws.append([sheet, col, req, meaning, example])
    for col, width in zip("ABCDE", (22, 20, 26, 100, 60)):
        ws.column_dimensions[col].width = width
    for row in ws.iter_rows(min_row=hdr_row + 1):
        row[3].alignment = Alignment(wrap_text=True, vertical="top")

    head_fill = PatternFill("solid", fgColor="DDEBF7")
    for sheet, cols in SHEETS.items():
        s = wb.create_sheet(sheet)
        s.append([c for c, _, _, _ in cols])
        for row in EXAMPLE_ROWS.get(sheet, []):
            assert len(row) == len(cols), (sheet, row)
            s.append([None if v == "" else v for v in row])
        for i, (col, req, meaning, example) in enumerate(cols, 1):
            cell = s.cell(row=1, column=i)
            cell.font = Font(bold=True)
            cell.fill = head_fill
            cell.comment = Comment(f"Required: {req}\n{meaning}\nExample: {example}", "NanoDRSProfiler",
                                   width=320, height=140)
            letter = cell.column_letter
            s.column_dimensions[letter].width = max(14, min(60, len(str(example)) + 4))
            if (sheet, col) in DROPDOWNS:
                dv = DataValidation(type="list", formula1=f'"{DROPDOWNS[(sheet, col)]}"', allow_blank=True,
                                    showErrorMessage=True, errorTitle="Invalid value",
                                    error=f"{col} must be one of {DROPDOWNS[(sheet, col)]}")
                dv.add(f"{letter}2:{letter}1000")
                s.add_data_validation(dv)
        s.freeze_panes = "A2"

    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    wb.save(path)


def main():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default=os.path.join(here, "config", "experiments_template.xlsx"))
    a = p.parse_args()
    build(a.out)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
