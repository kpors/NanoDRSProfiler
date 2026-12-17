#!/usr/bin/env bash
# Create every conda env of NanoDRSProfiler from envs/*.yml (linux-64 cluster).
# Envs that already exist are skipped. Uses mamba when available, otherwise conda.
#
#   bash envs/create_all.sh            # all envs
#   bash envs/create_all.sh isomod_isoquant isomod_modkit   # only these
#
# WarpDemuX (barcoded experiments only) has no yml: install it by its own instructions into the
# env named under conda_envs.warpdemux in config/pipeline.yaml (see README).
set -euo pipefail

ENV_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
YES=()
if command -v mamba >/dev/null 2>&1; then
    TOOL=mamba
    YES=(-y)          # mamba asks for confirmation; conda env create does not (older conda has no -y)
elif command -v conda >/dev/null 2>&1; then
    TOOL=conda
else
    echo "neither mamba nor conda found on PATH" >&2
    exit 1
fi

if [ "$#" -gt 0 ]; then
    names=("$@")
else
    names=()
    for yml in "$ENV_DIR"/*.yml; do names+=("$(basename "$yml" .yml)"); done
fi

existing=$(conda env list | awk '!/^#/ && NF {print $1}')
failed=()
for name in "${names[@]}"; do
    yml="$ENV_DIR/$name.yml"
    if [ ! -f "$yml" ]; then
        echo "no $yml" >&2
        failed+=("$name")
        continue
    fi
    if printf '%s\n' "$existing" | grep -qx "$name"; then
        echo "== $name exists, skipped"
        continue
    fi
    echo "== creating $name ($TOOL env create -f $yml)"
    if ! "$TOOL" env create ${YES[@]+"${YES[@]}"} -f "$yml"; then
        echo "!! $name failed" >&2
        failed+=("$name")
    fi
done

if [ "${#failed[@]}" -gt 0 ]; then
    echo "failed: ${failed[*]}" >&2
    echo "isomod_uncalled4: if only the pip build of uncalled4 failed, run" >&2
    echo "  conda activate isomod_uncalled4 && pip install --no-build-isolation uncalled4==4.1.0" >&2
    exit 1
fi
echo "done"
