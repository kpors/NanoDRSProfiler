"""Shared helpers: a fake run folder (empty pod5 files, tiny FASTAs) on which the workflow is built."""
import os
import runpy
import subprocess
import sys
import textwrap

import pytest

PIPELINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

TX_FA = ">ENSTA|GENEA|\n" + "ACGT" * 30 + "\n>ENSTB|GENEB|\n" + "ACGTTGCA" * 10 + "\n"
TG_FA = ">TG1\n" + "ACGGTACCAT" * 20 + "\n"
TG_GTF = ('TG1\tcustom\ttranscript\t1\t200\t.\t+\t.\tgene_id "TG1"; transcript_id "TG1.t1";\n'
          'TG1\tcustom\texon\t1\t200\t.\t+\t.\tgene_id "TG1"; transcript_id "TG1.t1";\n')


def experiments_yaml(root, extra=""):
    return textwrap.dedent(f"""\
        runs:
          run1:
            pod5_dir: {root}/data/run1
          run2:
            pod5_dir: {root}/data/run2
            warpdemux_model: WDX12_rna004_v0_4_4
        experiments:
          exp1:
            transcriptome_fasta: {root}/data/tx.fa
            samples:
              - {{sample: lipo, run: run1, pod5_subdir: a}}
              - {{sample: stx, run: run1, pod5_subdir: b}}
              - {{sample: ctrl, run: run2, barcode: WDX_bc03}}
              - {{sample: mut, run: run2, barcode: WDX_bc04}}
            transgenes:
              - {{id: TG1, fasta: {root}/data/tg1.fa, gtf: {root}/data/tg1.gtf, samples: [lipo, stx, ctrl, mut]}}
            mod_transcript_positions:
              TG1:
                - 30: site one
                - 80
              ENSTA|GENEA|:
                - 20
            uncalled4:
              comparisons:
                - {{control: lipo, tests: [stx]}}
                - {{control: ctrl, tests: [mut]}}
                - {{sample: stx}}
            isoform_targets:
              - {{id: TG1, type: construct}}
        """) + extra


@pytest.fixture
def run_folder(tmp_path):
    """A run folder made by new_run.py, with fake data. Returns (folder, write(experiments_text))."""
    root = tmp_path
    for d, files in (("data/run1/a", ["x1.pod5", "x2.pod5"]), ("data/run1/b", ["y1.pod5"]), ("data/run2", ["z.pod5"])):
        os.makedirs(root / d)
        for f in files:
            (root / d / f).write_text("x")
    (root / "data/tx.fa").write_text(TX_FA)
    (root / "data/tg1.fa").write_text(TG_FA)
    (root / "data/tg1.gtf").write_text(TG_GTF)
    folder = root / "analysis"
    subprocess.run([sys.executable, os.path.join(PIPELINE, "new_run.py"), str(folder)], check=True,
                   capture_output=True)

    def write(text=None):
        (folder / "config" / "experiments.yaml").write_text(text if text is not None else experiments_yaml(root))
        return folder

    write()
    return folder, write, root


def build(folder):
    """Build the workflow of a run folder; returns {target name: target}."""
    cwd = os.getcwd()
    os.chdir(folder)
    try:
        sys.modules.pop("templates", None)
        for m in [m for m in sys.modules if m.startswith("templates.")]:
            sys.modules.pop(m)
        wf = runpy.run_path(str(folder / "workflow.py"))["gwf"]
    finally:
        os.chdir(cwd)
    return wf.targets
