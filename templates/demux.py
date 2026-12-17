"""
templates/demux.py
==================
GWF task templates for WarpDemuX demultiplexing (stage 1, only for pod5
folders with barcoded samples). The pod5 files are NOT split by barcode here: the
plan's <sample>.map.tsv read lists are used to split the run's basecalled BAM
instead (templates/basecall.py split_bam_by_ids). Each function returns an
`AnonymousTarget` and takes every setting as an explicit argument;
workflow.py wires these into the DAG. `output_dir` is the pod5 folder's
run-level folder (<output_dir>/temp/runs/<run>/<subdir>).

Templates
---------
barcode_detection   warpdemux demux on one pod5 file / batch -> <input_id>_barcodes.tsv
plan_split          read_id -> sample tables (<sample>.map.tsv), from the prediction
                    tables only (no pod5 scan); only the read ids are used downstream
"""
import os
import shlex

from gwf import AnonymousTarget


def _q(path):
    return shlex.quote(str(path))


def _qs(paths):
    return ' '.join(_q(p) for p in paths)


def _activate(conda_env):
    return f'''
set -eo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate {conda_env}
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH"
'''


def barcode_detection(pod5_files, pod5_subdir, input_id, output_dir, model_name,
                      conda_env, tools_script, options):
    """Detect WarpDemuX barcodes in a list of pod5 files.

    warpdemux writes into a new <output_dir>/demux/<run>/<input_id>/warpdemux_<model>_<date>_<uuid>/
    folder on every run; its predictions/*.csv.gz are merged into one TSV
    (<input_id>_barcodes.tsv, header without the leading '#').
    """
    demux_dir = os.path.join(output_dir, 'demux', pod5_subdir, input_id)
    out_tsv = os.path.join(output_dir, 'demux', pod5_subdir, input_id + '_barcodes.tsv')

    inputs = {'pod5': list(pod5_files)}
    outputs = {'barcodes': out_tsv}

    spec = _activate(conda_env) + f'''
mkdir -p {_q(demux_dir)}
# remove output of earlier (e.g. crashed) attempts; warpdemux makes a new uuid folder each run
rm -rf {_q(demux_dir)}/warpdemux_{model_name}_*

warpdemux demux -i {_qs(pod5_files)} -o {_q(demux_dir)} -m {model_name} -j {max(options['cores'] - 1, 1)}

python {_q(tools_script)} collect --demux-dir {_q(demux_dir)} --out {_q(out_tsv)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def plan_split(prediction_tsvs, pod5_subdir, run_tag, output_dir, barcode_map, samples,
               unclassified_name, min_confidence, conda_env, tools_script, options):
    """Assign every read of one run folder to its sample (one <sample>.map.tsv each),
    streamed from the collected WarpDemuX tables. The pod5 files are not read; reads in
    WarpDemuX's failed_reads (next to each table, see barcode_detection) go to unclassified.

    barcode_map : {barcode_number: sample_name}, e.g. {3: 'Sample_A'}
    samples     : all output sample names (incl. unclassified_name if used);
                  one <sample>.map.tsv is written per name.
    unclassified_name : '' to discard noise / failed / unpredicted reads.
    """
    plan_dir = os.path.join(output_dir, 'split', pod5_subdir, 'plan')
    maps = {s: os.path.join(plan_dir, f'{s}.map.tsv') for s in samples}
    # <input_id>_barcodes.tsv -> its warpdemux -o folder <input_id>/
    demux_dirs = [p[:-len('_barcodes.tsv')] for p in prediction_tsvs]

    inputs = {'barcodes': list(prediction_tsvs)}
    outputs = {
        'maps': maps,
        'counts': os.path.join(plan_dir, 'read_status_counts.tsv'),
        'summary': os.path.join(plan_dir, 'plan_summary.tsv'),  # written last
    }

    bc_args = [f'{bc}={s}' for bc, s in barcode_map.items()]
    spec = _activate(conda_env) + f'''
python {_q(tools_script)} plan \\
    --predictions {_qs(prediction_tsvs)} \\
    --demux-dirs {_qs(demux_dirs)} \\
    --barcode-map {_qs(bc_args)} \\
    --out-dir {_q(plan_dir)} \\
    --prefix {_q(run_tag)} \\
    --min-confidence {min_confidence} \\
    --unclassified-name {_q(unclassified_name)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
