"""The workflow builds on a fake run folder, puts the final files in results/, and stops with a
clear message on configuration errors."""
import os

import pytest

from conftest import build, experiments_yaml


def outputs(targets):
    out = {}
    for name, t in targets.items():
        vals = t.outputs.values() if isinstance(t.outputs, dict) else t.outputs
        for v in vals:
            for p in (v if isinstance(v, (list, tuple)) else v.values() if isinstance(v, dict) else [v]):
                assert p not in out, f"{p} is made by {out[p]} and {name}"
                out[p] = name
    return out


def test_builds_and_results_layout(run_folder):
    folder, _, _ = run_folder
    targets = build(folder)
    out = outputs(targets)
    res = os.path.join(str(folder), "results", "exp1")
    expected = [
        "figures/exp1_TG1_transcript_modifications_coverage.pdf",
        "figures/exp1_ENSTA_GENEA__transcript_modifications_coverage.pdf",
        "figures/stx_vs_lipo_modification_signatures.pdf",
        "figures/mut_vs_ctrl_modification_signatures.pdf",
        "figures/stx_modification_signatures.pdf",
        "figures/exp1_per_read_current.pdf",
        "figures/TG1_isoforms_polya_len.pdf",
        "figures/TG1_sashimi.pdf",
        "quantity/TG1_splice_patterns.tsv",
        "quantity/exp1_nanocount_est_count.tsv",
        "quantity/exp1_nanocount_tpm.tsv",
        "quantity/exp1_lipo_nanocount.tsv",
    ]
    for f in expected:
        assert os.path.join(res, f) in out, f
    # nothing else in results/, everything else in temp/ or pipeline_info/
    for p in out:
        rel = os.path.relpath(p, str(folder))
        assert rel.split(os.sep)[0] in ("results", "temp", "pipeline_info"), rel
    assert "PipelineInfo" in targets


def test_round2_feeds_modifications(run_folder):
    folder, _, _ = run_folder
    targets = build(folder)
    spec = targets["exp1_R2Basecall_lipo"].spec
    assert "--modified-bases-threshold 0" in spec
    assert "--modified-bases-threshold 0.05" in targets["Run_run1_a_Basecall_chunk000"].spec
    for name in ("exp1_Pileup2O_lipo", "exp1_U4Align_lipo"):
        assert "bam_round2" in targets[name].spec, name
    assert "round2.pod5" in str(targets["exp1_U4Align_lipo"].inputs)


@pytest.mark.parametrize("extra, message", [
    ("    output_dir: /somewhere\n", "unknown key"),
    ("", None),
])
def test_unknown_experiment_key(run_folder, extra, message):
    folder, write, root = run_folder
    text = experiments_yaml(root).replace("    transcriptome_fasta:", extra + "    transcriptome_fasta:", 1)
    write(text)
    if message is None:
        build(folder)
        return
    with pytest.raises(SystemExit, match=message):
        build(folder)


def test_comparison_with_unknown_sample(run_folder):
    folder, write, root = run_folder
    write(experiments_yaml(root).replace("{control: lipo, tests: [stx]}", "{control: lipo, tests: [nobody]}"))
    with pytest.raises(SystemExit, match="not a sample of this experiment"):
        build(folder)


def test_old_comparison_form_is_refused(run_folder):
    folder, write, root = run_folder
    write(experiments_yaml(root).replace("{control: lipo, tests: [stx]}", "{test: stx, controls: [lipo]}"))
    with pytest.raises(SystemExit, match='"control:" and "tests:"'):
        build(folder)
