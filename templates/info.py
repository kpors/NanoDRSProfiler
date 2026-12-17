"""
templates/info.py
=================
PipelineInfo: what produced the results, in <output_dir>/pipeline_info/.

    VERSION                       NanoDRSProfiler version (+ git commit when run from a git clone)
    config/                       copies of pipeline.yaml, experiments.yaml and the Excel sheets next to them
    software_versions.tsv         tool versions (Dorado and its models, modkit, Uncalled4, IsoQuant, ...)
    conda_envs/<env>.yml          `conda env export` of every conda environment the pipeline uses
"""
import os
import shlex

from gwf import AnonymousTarget

# (tool, conda_envs key or None for Dorado itself, command printing its version)
TOOLS = [
    ('samtools', 'dorado', 'samtools --version | head -1'),
    ('pod5', 'pod5', 'pod5 --version'),
    ('modkit', 'modkit', 'modkit --version'),
    ('uncalled4', 'uncalled4', 'uncalled4 --version 2>&1 | tail -1'),
    ('NanoCount', 'nanocount', 'NanoCount --version 2>&1 | tail -1'),
    ('IsoQuant', 'isoquant', 'isoquant.py --version 2>&1 | tail -1'),
    ('minimap2', 'isoquant', 'minimap2 --version'),
    ('gffread', 'gffread', 'gffread --version'),
    ('SQANTI3', 'sqanti3', 'sqanti3_qc.py --version 2>&1 | tail -1'),
    ('python (plots)', 'plot', 'python --version 2>&1'),
    ('matplotlib (plots)', 'plot', 'python -c "import matplotlib; print(matplotlib.__version__)"'),
    ('WarpDemuX', 'warpdemux', 'pip show warpdemux 2>/dev/null | grep -i ^version | cut -d" " -f2'),
]


def pipeline_info(pipeline_dir, config_files, envs, dorado_bin, dorado_model, modified_bases, out_dir,
                  conda_env, options):
    """envs: {conda_envs key: env name}. A tool whose env is missing gets 'not available' (e.g.
    WarpDemuX when no sample is barcoded) instead of failing the job."""
    version_file = os.path.join(pipeline_dir, 'VERSION')
    inputs = {'version': version_file, 'config': list(config_files)}
    outputs = {'version': os.path.join(out_dir, 'VERSION'),
               'software': os.path.join(out_dir, 'software_versions.tsv')}
    cfg_dir = os.path.join(out_dir, 'config')
    env_dir = os.path.join(out_dir, 'conda_envs')
    sw = outputs['software']

    lines = [f'printf "tool\\tenvironment\\tversion\\n" > {sw}.tmp',
             f'v=$(KMP_AFFINITY=disabled {shlex.quote(dorado_bin)} --version 2>&1 | tail -1 || echo "not available")',
             f'printf "dorado\\t-\\t%s\\n" "$v" >> {sw}.tmp',
             f'printf "dorado model\\t-\\t%s\\n" {shlex.quote(os.path.basename(str(dorado_model).rstrip("/")))} >> {sw}.tmp',
             f'printf "dorado modified-base models\\t-\\t%s\\n" {shlex.quote(" ".join(modified_bases))} >> {sw}.tmp']
    for tool, key, cmd in TOOLS:
        env = envs.get(key)
        if not env:
            continue
        lines.append(f'v=$( (conda activate {env} && {cmd}) 2>/dev/null | tr "\\t\\n" "  " || true)')
        lines.append(f'printf "%s\\t%s\\t%s\\n" {shlex.quote(tool)} {env} "${{v:-not available}}" >> {sw}.tmp')
    for env in sorted(set(envs.values())):
        lines.append(f'conda env export -n {env} > {env_dir}/{env}.yml 2>/dev/null || '
                     f'echo "# environment {env} not found" > {env_dir}/{env}.yml')
    copies = '\n    '.join(f'cp {shlex.quote(f)} {cfg_dir}/' for f in config_files)
    body = '\n    '.join(lines)

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -uo pipefail
    mkdir -p {cfg_dir} {env_dir}
    {copies}

    version=$(cat {shlex.quote(version_file)})
    commit=$(git -C {shlex.quote(pipeline_dir)} rev-parse --short HEAD 2>/dev/null || true)
    {{ echo "NanoDRSProfiler $version${{commit:+ (git $commit)}}"; echo "run on $(date '+%Y-%m-%d %H:%M') by $USER on $(hostname)"; }} > {outputs['version']}

    {body}
    mv {sw}.tmp {sw}
    """
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
