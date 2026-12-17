"""The Excel template converts to an experiments.yaml with the same content as the commented example."""
import os
import subprocess
import sys

import yaml

PIPELINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(PIPELINE, "scripts")


def test_template_converts(tmp_path):
    xlsx = tmp_path / "sheet.xlsx"
    subprocess.run([sys.executable, os.path.join(SCRIPTS, "make_samplesheet_template.py"), "--out", str(xlsx)],
                   check=True)
    pipe = yaml.safe_load(open(os.path.join(PIPELINE, "config", "pipeline.yaml")))
    pipe["genome_fasta"] = "/data/reference/genome.fa"      # the example discovers transgene isoforms
    (tmp_path / "pipeline.yaml").write_text(yaml.safe_dump(pipe))
    out = tmp_path / "experiments.yaml"
    subprocess.run([sys.executable, os.path.join(SCRIPTS, "make_experiments_yaml.py"), "--xlsx", str(xlsx),
                    "--out", str(out), "--pipeline-yaml", str(tmp_path / "pipeline.yaml")], check=True)
    made = yaml.safe_load(out.read_text())
    example = yaml.safe_load(open(os.path.join(PIPELINE, "config", "experiments.yaml")))
    assert made["runs"] == example["runs"]
    assert list(made["experiments"]) == list(example["experiments"])
    for exp in made["experiments"]:
        assert made["experiments"][exp]["samples"] == example["experiments"][exp]["samples"], exp


def test_clean_name():
    sys.path.insert(0, SCRIPTS)
    from clean_inputs import clean_name
    assert clean_name("JAK2-201") == "JAK2_201"
    assert clean_name("ENST1.4|GENE|") == "ENST1.4|GENE|"
