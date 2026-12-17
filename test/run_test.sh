#!/usr/bin/env bash
# Run NanoDRSProfiler on a small test data set and check the outputs. The data are not part of the
# repository: give their folder with --data (default test/data/; see test/README.md).
#
#   bash test/run_test.sh [--data /path/to/test_data] --account <slurm account> --gpu-queue <gpu partition> \
#        [--dorado /path/to/bin/dorado] [--model /path/to/rna004_sup@v6.0.0]
#   bash test/run_test.sh --local [--dorado ...] [--model ...]       # one machine with an NVIDIA GPU
#
# Without --dorado / --model the values of config/pipeline.yaml are used. The run folder is
# test/run/ (made again on every call). Run it from the isomod_gwf environment.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PIPELINE=$(dirname "$HERE")
RUN="$HERE/run"
DATA="$HERE/data" ACCOUNT="" GPU_QUEUE="" DORADO="" MODEL="" LOCAL=0 TIMEOUT_MIN=240

while [ $# -gt 0 ]; do
    case "$1" in
        --data) DATA=$(cd "$2" && pwd); shift 2 ;;
        --account) ACCOUNT=$2; shift 2 ;;
        --gpu-queue) GPU_QUEUE=$2; shift 2 ;;
        --dorado) DORADO=$2; shift 2 ;;
        --model) MODEL=$2; shift 2 ;;
        --local) LOCAL=1; shift ;;
        --timeout) TIMEOUT_MIN=$2; shift 2 ;;
        -h|--help) sed -n '2,11p' "$0"; exit 0 ;;
        *) echo "unknown option $1 (see --help)" >&2; exit 1 ;;
    esac
done
if [ "$LOCAL" -eq 0 ] && { [ -z "$ACCOUNT" ] || [ -z "$GPU_QUEUE" ]; }; then
    echo "give --account and --gpu-queue (Slurm), or --local" >&2; exit 1
fi
[ -s "$DATA/pod5/test_ivt.pod5" ] || { echo "$DATA/pod5/test_ivt.pod5 is missing (see test/README.md)" >&2; exit 1; }
command -v gwf >/dev/null || { echo "gwf not found: conda activate isomod_gwf" >&2; exit 1; }

rm -rf "$RUN"
python "$PIPELINE/new_run.py" "$RUN" > /dev/null
sed "s#@DATA@#$DATA#g" "$HERE/config/experiments.yaml" > "$RUN/config/experiments.yaml"
python - "$RUN/config/pipeline.yaml" "$ACCOUNT" "$GPU_QUEUE" "$DORADO" "$MODEL" <<'PY'
import sys, yaml
path, account, gpu_queue, dorado, model = sys.argv[1:]
p = yaml.safe_load(open(path))
if account:
    p["slurm"]["account"] = account
if gpu_queue:
    p["slurm"]["gpu_queue"] = gpu_queue
if dorado:
    p["dorado"]["bin"] = dorado
if model:
    p["dorado"]["model"] = model
for step, res in p["resources"].items():      # small data: short jobs
    res["walltime"] = "01:00:00"
    res["memory"] = "16g" if step in ("align", "u4_align", "transgene_align", "nanocount", "plot") else res["memory"]
yaml.safe_dump(p, open(path, "w"), sort_keys=False)
PY

cd "$RUN"
if [ "$LOCAL" -eq 1 ]; then
    BACKEND=(-b local)
    gwf "${BACKEND[@]}" workers -n 4 > "$RUN/workers.log" 2>&1 &
    WORKERS=$!
    trap 'kill $WORKERS 2>/dev/null || true' EXIT
    sleep 5
else
    BACKEND=()
    gwf config set backend slurm > /dev/null
fi
gwf "${BACKEND[@]}" run
echo "submitted; waiting for the jobs (gwf status in $RUN shows progress)"

FINAL="$RUN/results/ivt_test/figures/ivt_mut_vs_ivt_wt_modification_signatures.pdf"
for ((i = 0; i < TIMEOUT_MIN * 2; i++)); do
    status=$(gwf "${BACKEND[@]}" status 2>/dev/null || true)
    if echo "$status" | grep -qi "failed"; then
        echo "$status" | grep -i failed >&2
        echo "a job failed: see gwf logs -e <target> in $RUN" >&2; exit 1
    fi
    if ! echo "$status" | grep -qiE "shouldrun|submitted|running"; then
        break
    fi
    sleep 30
done
[ -s "$FINAL" ] || { echo "the run did not finish within $TIMEOUT_MIN minutes" >&2; exit 1; }
bash "$HERE/check_outputs.sh" "$RUN"
