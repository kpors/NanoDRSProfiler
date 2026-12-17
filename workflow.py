"""
workflow.py
===========
NanoDRSProfiler: one gwf workflow from raw nanopore direct-RNA pod5 files to a custom
transcriptome, transcript counts, per-transcript RNA modification figures (modkit, Uncalled4)
and isoform figures (IsoQuant). Reads are basecalled twice: round 1 (all reads, Dorado's
modified-base threshold 0.05) for the reference, alignment, counts and isoforms; round 2 (only
the reads on mod_transcript_positions transcripts, threshold 0) for every modification output.

Everything is read from two files in the run folder's config/ (made by new_run.py):

    config/experiments.yaml   the sequencing runs, and which experiments to run on them
    config/pipeline.yaml      output folder, tools, models, conda envs, SLURM resources

Output (output_dir in pipeline.yaml; relative paths are relative to the run folder):

    results/<experiment>/figures/    the final figures      results/<experiment>/quantity/   final tables
    pipeline_info/                   version, configs, tool versions, conda environments
    temp/                            everything else (runs/, references/, <experiment>/)

Run-level DAG (once per used pod5 folder; target names start with Run_<run>_<subdir>_, P below):
    P_SplitPod5_<file>              only pod5 files > dorado.max_pod5_bytes: N equal parts
    P_Basecall_chunkNNN             one GPU job per pod5 part / per dorado.files_per_job small files
      -> P_MergeBasecalls           samtools cat -> basecall/<run>_<subdir>.unaligned.bam (not with one chunk)
    folders with barcoded samples only
    P_Demux_<id> -> P_PlanSplit     WarpDemuX, read id lists per barcode; the barcodes are the union
                                    over all experiments using the folder (others: unclassified)
      -> P_SplitBam_bcNN            barcodes/<run>_<subdir>_bcNN.unaligned.bam

DAG per experiment (every target name starts with <experiment>_):

 1 CleanInput_<name>_<key>          clean-up copy of every reference input (temp/references/inputs/<key>/):
                                    names with characters outside [A-Za-z0-9_.|] -> '_', FASTA letters outside
                                    ACGTUN -> N. Names written in experiments.yaml are cleaned the same way.
 Transgene sets: a transgene's samples: key lists the samples that carry it (blank = all). Samples with
 the same set of transgenes share a reference; with one set per experiment the names below have no
 _<set> suffix, otherwise _<set> = hash of the set's transgene ids.
 2 reference transcriptome
    2a (when a transgene has discover_isoforms: yes)
    TransgeneRef                    discovery transgenes + their GTFs (IsoQuant's reference)
    TransgeneAlignRef[_<set>]       genome + a set's transgenes (alignment)
      -> TransgeneAlign_<sample>    spliced alignment; keeps reads on the sample's discovery transgenes
        -> TransgeneIsoQuant[_<key>]  one IsoQuant run per distinct discovery_samples set
          -> [Sqanti3QC_<id> -> Sqanti3Filter_<id>] -> TransgeneIsoforms_<id>
    BuildTranscriptome[_<set>]      transcriptome + the set's transgenes + their discovered isoforms
 3 Align_<sample>                   dorado aligner (-N 10, secondaries kept) on the sample's reference
     -> Filter_<sample>             primary mapped reads only
 4 NanoCount_<sample> -> QuantTable                       results/<exp>/quantity/
 4b R2ReadIds_<sample>              pod5 read ids of the Filter reads on the sample's position transcripts
     -> R2Pod5_<sample>             pod5 filter -> one small pod5 file
     -> R2Basecall_<sample>         dorado, --modified-bases-threshold dorado.round2.modified_bases_threshold (0)
     -> R2Align_<sample> -> R2Filter_<sample>   primary alignments on the position transcripts
 5 (round-2 reads only)
   PileupM6A_<sample>, Pileup2O_<sample> -> ZoomPlot_<transcript>
                                    results/<exp>/figures/<exp>_<transcript>_transcript_modifications_coverage.pdf
   U4Align_<sample> -> Convert_<transcript>_<sample> -> PlotSignature_* -> SignaturesPDF_<pair>
                                    results/<exp>/figures/<test>_vs_<control>_modification_signatures.pdf
     -> PerReadCurrentPDF           results/<exp>/figures/<exp>_per_read_current.pdf
 6 IsoformGroup_<id>, IsoformRef_<id>, IsoExtract_<sample> -> IsoRealign_<id>_<sample>
     -> IsoQuant_<id> -> IsoTables_<id> (results/<exp>/quantity/<id>_splice_patterns.tsv)
     -> IsoPlots_<id> (results/<exp>/figures/<id>_isoforms_polya_len.pdf, <id>_sashimi.pdf)
PipelineInfo                        pipeline_info/

Set NANODRS_CONFIG_DIR to use a config folder other than ./config.
"""
import glob
import json
import hashlib
import math
import os
import re
import sys
from collections import defaultdict

import yaml
from gwf import Workflow

from templates import align, basecall, demux, info, inputs, isoform, modkit, quantify, reference, round2, transgene, uncalled4

HERE = os.path.dirname(os.path.abspath(__file__))
CONFIG_DIR = os.path.abspath(os.environ.get('NANODRS_CONFIG_DIR') or os.path.join(os.getcwd(), 'config'))
SCRIPTS = os.path.join(HERE, 'scripts')
sys.path.insert(0, SCRIPTS)
import clean_inputs  # noqa: E402  (the name-cleaning rule shared with the converter and the clean-up job)

CLEAN_INPUTS = os.path.join(SCRIPTS, 'clean_inputs.py')
POD5_TOOLS = os.path.join(SCRIPTS, 'pod5_split_tools.py')
SPLIT_BAM = os.path.join(SCRIPTS, 'split_bam_by_ids.py')
BUILD_TX = os.path.join(SCRIPTS, 'build_transcriptome.py')
RUN_ISOQUANT = os.path.join(SCRIPTS, 'run_isoquant.py')
TG_ISOFORMS = os.path.join(SCRIPTS, 'transgene_isoforms.py')
TG_REFERENCE = os.path.join(SCRIPTS, 'transgene_reference.py')
NANOCOUNT_TABLE = os.path.join(SCRIPTS, 'nanocount_table.py')
ISO_REF = os.path.join(SCRIPTS, 'isoform_reference.py')
EXTRACT = os.path.join(SCRIPTS, 'extract_construct_reads.py')
SPLICE_TABLES = os.path.join(SCRIPTS, 'splice_tables.py')
PLOT_SPLICING = os.path.join(SCRIPTS, 'plot_splicing.py')
SIGNATURE_SCRIPT = os.path.join(SCRIPTS, 'plot_modification_signature.py')
PNGS_TO_PDF = os.path.join(SCRIPTS, 'pngs_to_pdf.py')
PER_READ_SCRIPT = os.path.join(SCRIPTS, 'plot_per_read_current.py')
ZOOM_SCRIPT = os.path.join(SCRIPTS, 'compare_experiments_target_zooms.py')

with open(os.path.join(CONFIG_DIR, 'pipeline.yaml')) as fh:
    PIPE = yaml.safe_load(fh)
with open(os.path.join(CONFIG_DIR, 'experiments.yaml')) as fh:
    DOC = yaml.safe_load(fh)

ENVS = PIPE['conda_envs']
# every conda_envs key a template activates (envs/*.yml; warpdemux only for barcoded runs)
ENV_KEYS = ('dorado', 'pod5', 'warpdemux', 'modkit', 'uncalled4', 'plot', 'nanocount', 'isoquant',
            'sqanti3', 'gffread')
_missing = [k for k in ENV_KEYS if not ENVS.get(k)]
if _missing:
    raise SystemExit(f'pipeline.yaml conda_envs is missing: {", ".join(_missing)} '
                     f'(see envs/ and the README section "Software / conda environments")')
SLURM = PIPE['slurm']
DEMUX = PIPE['demux']
DORADO = PIPE['dorado']
ISO = PIPE.get('isoform') or {}
# two basecalling rounds. Round 1 (all reads) keeps Dorado's default 0.05; round 2 (the reads on the
# mod_transcript_positions transcripts) writes every call (0), and only round 2 feeds the modification outputs
ROUND1_THRESHOLD = DORADO.get('modified_bases_threshold', 0.05)
ROUND2_THRESHOLD = (DORADO.get('round2') or {}).get('modified_bases_threshold', 0)
for _k, _v in (('dorado.modified_bases_threshold', ROUND1_THRESHOLD),
               ('dorado.round2.modified_bases_threshold', ROUND2_THRESHOLD)):
    if isinstance(_v, bool) or not isinstance(_v, (int, float)) or not 0 <= _v <= 1:
        raise SystemExit(f'pipeline.yaml {_k} must be a number from 0 to 1, not {_v!r}')
_ft = (PIPE.get('modkit') or {}).get('filter_threshold', 0.8)
if isinstance(_ft, bool) or not isinstance(_ft, (int, float)) or not 0 < _ft <= 1:
    raise SystemExit(f'pipeline.yaml modkit.filter_threshold must be a number above 0 and at most 1, not {_ft!r}')
TGD = PIPE.get('transgene_discovery') or {}
# output layout: results/ (final figures and tables), pipeline_info/ (configs, versions), temp/ (everything else)
OUTPUT_ROOT = os.path.normpath(os.path.join(os.path.dirname(CONFIG_DIR), str(PIPE['output_dir'])))
RESULTS_ROOT = os.path.join(OUTPUT_ROOT, 'results')
TEMP_ROOT = os.path.join(OUTPUT_ROOT, 'temp')
INFO_ROOT = os.path.join(OUTPUT_ROOT, 'pipeline_info')

defaults = {'account': SLURM['account']}
if SLURM.get('queue'):
    defaults['queue'] = SLURM['queue']
gwf = Workflow(defaults=defaults)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
# used when a step is missing from pipeline.yaml resources
DEFAULT_RESOURCES = {
    'clean_input':        {'cores': 1,  'memory': '4g',  'walltime': '04:00:00'},
    'reference':          {'cores': 1,  'memory': '8g',  'walltime': '02:00:00'},
    'transgene_ref':      {'cores': 1,  'memory': '4g',  'walltime': '01:00:00'},
    'split_pod5':         {'cores': 8,  'memory': '16g', 'walltime': '12:00:00'},
    'basecall':           {'cores': 8,  'memory': '16g', 'walltime': '12:00:00'},
    'merge_basecalls':    {'cores': 4,  'memory': '8g',  'walltime': '04:00:00'},
    'demux':              {'cores': 11, 'memory': '16g', 'walltime': '07:00:00'},
    'plan':               {'cores': 1,  'memory': '16g', 'walltime': '04:00:00'},
    'split_bam':          {'cores': 4,  'memory': '16g', 'walltime': '04:00:00'},
    'transgene_align_ref': {'cores': 1, 'memory': '8g',  'walltime': '04:00:00'},
    'transgene_align':    {'cores': 16, 'memory': '64g', 'walltime': '24:00:00'},
    'transgene_isoquant': {'cores': 16, 'memory': '64g', 'walltime': '24:00:00'},
    'sqanti3_qc':         {'cores': 8,  'memory': '32g', 'walltime': '12:00:00'},
    'sqanti3_filter':     {'cores': 2,  'memory': '16g', 'walltime': '02:00:00'},
    'transgene_isoforms': {'cores': 1,  'memory': '8g',  'walltime': '01:00:00'},
    'align':              {'cores': 16, 'memory': '64g', 'walltime': '12:00:00'},
    'filter':             {'cores': 4,  'memory': '8g',  'walltime': '02:00:00'},
    'nanocount':          {'cores': 4,  'memory': '32g', 'walltime': '12:00:00'},
    'quant_table':        {'cores': 1,  'memory': '8g',  'walltime': '01:00:00'},
    'modkit':             {'cores': 4,  'memory': '16g', 'walltime': '24:00:00'},
    'zoom_plot':          {'cores': 1,  'memory': '4g',  'walltime': '01:00:00'},
    'u4_align':           {'cores': 16, 'memory': '64g', 'walltime': '12:00:00'},
    'stats':              {'cores': 2,  'memory': '8g',  'walltime': '00:30:00'},
    'plot':               {'cores': 1,  'memory': '4g',  'walltime': '00:15:00'},
    'isoform_ref':        {'cores': 1,  'memory': '8g',  'walltime': '01:00:00'},
    'iso_extract':        {'cores': 4,  'memory': '8g',  'walltime': '04:00:00'},
    'iso_realign':        {'cores': 8,  'memory': '16g', 'walltime': '02:00:00'},
    'iso_isoquant':       {'cores': 8,  'memory': '32g', 'walltime': '08:00:00'},
    'iso_report':         {'cores': 1,  'memory': '16g', 'walltime': '02:00:00'},
    'pipeline_info':      {'cores': 1,  'memory': '2g',  'walltime': '00:30:00'},
    'round2_ids':         {'cores': 1,  'memory': '4g',  'walltime': '01:00:00'},
    'round2_pod5':        {'cores': 4,  'memory': '8g',  'walltime': '06:00:00'},
    'round2_basecall':    {'cores': 8,  'memory': '16g', 'walltime': '06:00:00'},
    'round2_align':       {'cores': 8,  'memory': '32g', 'walltime': '04:00:00'},
}


def opts(step, gpu=False):
    """gwf options for one step, from pipeline.yaml resources."""
    o = {**DEFAULT_RESOURCES[step], **((PIPE.get('resources') or {}).get(step) or {})}
    if gpu:
        o['queue'] = SLURM['gpu_queue']
        o['gres'] = SLURM['gpu_gres']
    return o


def safe(name):
    """file-name safe"""
    return ''.join(c if c.isalnum() or c in '_-.' else '_' for c in str(name))


def tname(name):
    """gwf target-name safe characters: [a-zA-Z0-9._]"""
    return ''.join(c if (c.isascii() and c.isalnum()) or c in '_.' else '_' for c in str(name))


def texp(exp):
    """Experiment prefix of every target name. gwf names must start with a
    letter or '_', so an experiment starting with a digit (e.g.
    20261001_SMARTRNA_JAK) gets a leading '_'."""
    out = tname(exp)
    return out if out[:1].isalpha() or out[:1] == '_' else '_' + out


def as_bool(value, what='barcoded'):
    """YAML reads `yes` as True; also accept the strings yes/no/true/false."""
    if isinstance(value, bool):
        return value
    if str(value).strip().lower() in ('yes', 'y', 'true', '1'):
        return True
    if str(value).strip().lower() in ('no', 'n', 'false', '0'):
        return False
    raise SystemExit(f'{what} must be yes or no, got {value!r}')


BARCODE = re.compile(r'WDX_bc(\d+)', re.IGNORECASE)


def barcode_number(name, where):
    """'WDX_bc03' -> 3 (the value WarpDemuX writes in predicted_barcode)"""
    m = BARCODE.fullmatch(str(name).strip())
    if not m:
        raise SystemExit(f'{where}: barcode {name!r} is not a WarpDemuX barcode name; '
                         f'write it as WDX_bc<number>, e.g. WDX_bc03')
    return int(m.group(1))


def barcode_label(number):
    return f'WDX_bc{number:02d}'


def find_pod5(pod5_root, where=''):
    files = sorted(glob.glob(os.path.join(pod5_root, '**', '*.pod5'), recursive=True))
    if not files:
        raise SystemExit(f'{where + ": " if where else ""}No *.pod5 files found under {pod5_root}')
    return files


def pod5_id(pod5_root, path):
    """File id of a pod5 file, unique within its run folder (sub-folders joined by __)."""
    return safe(os.path.relpath(path, pod5_root)[:-len('.pod5')].replace(os.sep, '__'))


def demux_units(pod5_root):
    """[(input_id, [pod5 files])] for one run folder, per demux.files_per_job."""
    files = find_pod5(pod5_root)
    n = DEMUX['files_per_job']
    if n is None:
        return [('all', files)]
    if n == 1:
        ids = [pod5_id(pod5_root, f) for f in files]
        if len(set(ids)) != len(ids):
            raise SystemExit(f'Duplicate pod5 file names under {pod5_root}')
        check_target_names(ids, f'pod5 files under {pod5_root}')
        return list(zip(ids, ([f] for f in files)))
    return [(f'batch{i // n:04d}', files[i:i + n]) for i in range(0, len(files), n)]


def parse_positions(cfg, exp=''):
    """mod_transcript_positions -> ({transcript: [positions]}, {(transcript, position): name}).
    Transcript names are cleaned like the reference copies (clean_name), so they match the
    cleaned sequence names.

    Each transcript takes a list whose items are either a plain position or a
    one-entry mapping 'position: name', or a mapping {position: name}:
        AUG269...:            AUG269...:
          - 1985                1985: 28S rRNA methylation site
          - 2017: U2 snRNA      2017: U2 snRNA methylation site
    """
    positions, names = {}, {}
    raw = cfg.get('mod_transcript_positions') or {}
    check_clean_clash(exp or 'experiments.yaml', 'mod_transcript_positions transcripts', [str(t) for t in raw])
    for original, items in raw.items():
        transcript = clean_name(original)
        if isinstance(items, dict):
            items = [{k: v} for k, v in items.items()]
        plist = []
        for item in items or []:
            if isinstance(item, dict):
                if len(item) != 1:
                    raise SystemExit(f'{original}: write one "position: name" per line, got {item}')
                (pos, name), = item.items()
            else:
                pos, name = item, ''
            pos = int(pos)
            plist.append(pos)
            if name:
                names[(transcript, pos)] = str(name)
        positions[transcript] = plist
    return positions, names


def write_if_changed(path, content):
    """Write only if the content differs. This file is re-executed on every gwf
    command, and rewriting unchanged files would bump their mtime and make gwf
    think every target depending on them is out of date."""
    if os.path.exists(path):
        with open(path) as f:
            if f.read() == content:
                return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(content)


def check_target_names(names, where):
    """Names that become part of target names must stay different after tname()
    ('a-b' and 'a_b' both give a_b); gwf would otherwise stop with 'Target ... already exists'."""
    seen = {}
    for n in names:
        t = tname(n)
        if t in seen and seen[t] != n:
            raise SystemExit(f'{where}: {seen[t]!r} and {n!r} give the same target name part {t!r} '
                             f'("-" and other characters become "_"); rename one of them')
        seen[t] = n


def require_safe(exp, what, name):
    """ids that become file names and sequence-name prefixes must be file-name safe."""
    if not name or safe(name) != str(name):
        raise SystemExit(f'{exp}: {what} {name!r} may only contain letters, digits, "_", "-" and "."')
    return str(name)


# ---------------------------------------------------------------------------
# clean-up copies of the reference inputs
# ---------------------------------------------------------------------------
def clean_name(name):
    """Names from the config (transgene ids, mod_transcript_positions transcripts, isoform target ids,
    gene names) get the rule of the cleaned reference copies: every character outside
    [A-Za-z0-9_.|] -> '_' (scripts/clean_inputs.py, also used by the converter)."""
    return clean_inputs.clean_name(str(name).strip())


def check_clean_clash(exp, what, names):
    """Two different names written in the config that become the same after cleaning."""
    seen = {}
    for n in names:
        c = clean_name(n)
        if c in seen and seen[c] != n:
            raise SystemExit(f'{exp}: {what} {seen[c]!r} and {n!r} both become {c!r} (characters outside '
                             f'[A-Za-z0-9_.|] are replaced by "_"); rename one of them')
        seen[c] = n


CLEANED = {}    # (kind, absolute path of the user's file) -> path of its cleaned copy (shared)


def inputs_root():
    return os.path.join(TEMP_ROOT, 'references', 'inputs')


def cleaned_input(exp, path, kind, what):
    """Path of the cleaned copy of a reference input (kind 'fasta' or 'gtf'), made by the target
    <exp>_CleanInput_<name>_<key> of the first experiment that uses the file, in
    <output_dir>/references/inputs/<key>/ (<key>: hash of the absolute path, so equal file names in
    different folders do not clash). The FASTA copy is named <cleaned name>_fixedN.<ext> when letters
    were replaced by N: gwf needs the name when it builds the DAG, so the file is scanned here once and
    the answer cached in references/inputs/scan_cache.json, keyed by path and checked against size and
    mtime (a changed file is scanned again)."""
    src = os.path.abspath(os.path.expanduser(str(path)))
    key = (kind, src)
    if key in CLEANED:
        return CLEANED[key]
    if not os.path.isfile(src):
        raise SystemExit(f'{exp}: {what} {path} is not a file')
    h = hashlib.sha1(f'{kind}:{src}'.encode()).hexdigest()[:8]
    folder = os.path.join(inputs_root(), h)
    base = os.path.basename(src)
    stem = tname(clean_name(re.sub(r'(\.gz)?$', '', base, flags=re.I).rsplit('.', 1)[0]))
    if kind == 'fasta':
        fixed, _ = clean_inputs.cached_needs_fix(src, os.path.join(inputs_root(), 'scan_cache.json'))
        tpl = inputs.clean_fasta(src=src, out=os.path.join(folder, clean_inputs.cleaned_file_name(src, fixed)),
                                 expect_fixed=fixed, script=CLEAN_INPUTS, conda_env=ENVS['plot'],
                                 options=opts('clean_input'))
    else:
        tpl = inputs.clean_gtf(src=src, out=os.path.join(folder, clean_inputs.cleaned_file_name(src, False)),
                               script=CLEAN_INPUTS, conda_env=ENVS['plot'], options=opts('clean_input'))
    t = gwf.target_from_template(name=f'{texp(exp)}_CleanInput_{stem}_{h}', template=tpl)
    CLEANED[key] = t.outputs[kind]
    return CLEANED[key]


def genome_input(exp, key):
    """Cleaned copy of pipeline.yaml genome_fasta / genome_gtf."""
    return cleaned_input(exp, PIPE[key], 'fasta' if key == 'genome_fasta' else 'gtf', f'pipeline.yaml {key}')


# ---------------------------------------------------------------------------
# config layout: runs (every sequencing run once) + experiments
# ---------------------------------------------------------------------------
LAYOUT_HELP = """experiments.yaml has two top-level sections (README.md, section "Configure"):

  runs:                                # one entry per sequencing run
    <run>:
      pod5_dir: /path/to/run           # the run's folder
      warpdemux_model: <model>         # only if a sample of this run has a barcode
  experiments:
    <experiment>:
      transcriptome_fasta: /path/transcripts.fa
      samples:
        - sample: lipo                 # sample name (used everywhere, as given)
          run: <run>
          pod5_subdir: exp_1_folder/lipo_pod5_folder   # sub-folder of pod5_dir with this sample's pod5
                                                       # files (may be nested); blank = the whole pod5_dir
          barcode: WDX_bc03            # blank = the whole pod5_subdir is this sample
          condition: control           # optional
      transgenes / mod_transcript_positions / uncalled4 / isoform_targets: see config/experiments.yaml"""

EXPERIMENT_KEYS = ('transcriptome_fasta', 'samples', 'transgenes', 'mod_transcript_positions',
                   'uncalled4', 'isoform_targets')
RUN_KEYS = ('pod5_dir', 'warpdemux_model')
SAMPLE_KEYS = ('sample', 'run', 'pod5_subdir', 'barcode', 'condition')
RUN_PREFIX = 'Run_'


def trun(run, load_id):
    """Prefix of every run-level target name, Run_<run>_<subdir> (gwf-safe like texp)."""
    return texp(f'{RUN_PREFIX}{run}_{load_id}')


def load_id(load):
    """file-name safe id of a pod5_subdir: 'all' for the whole pod5_dir, nested paths joined by '__'."""
    return 'all' if not load else safe(load.replace('/', '__'))


def blank(value):
    return value is None or str(value).strip() == ''


def load_layout(doc):
    """experiments.yaml -> ({run: settings}, {experiment: settings})."""
    if not isinstance(doc, dict) or 'runs' not in doc or 'experiments' not in doc:
        raise SystemExit('experiments.yaml has no top-level "runs:" and "experiments:" sections.\n\n'
                         + LAYOUT_HELP)
    extra = [str(k) for k in doc if k not in ('runs', 'experiments')]
    if extra:
        raise SystemExit(f'experiments.yaml: unknown top-level key(s) {", ".join(extra)}; only "runs:" and '
                         f'"experiments:" are allowed.\n\n' + LAYOUT_HELP)
    runs, exps = doc['runs'] or {}, doc['experiments'] or {}
    if not isinstance(runs, dict) or not isinstance(exps, dict):
        raise SystemExit('experiments.yaml: "runs:" and "experiments:" must each map names to settings.\n\n'
                         + LAYOUT_HELP)
    exps = {str(k): (v or {}) for k, v in exps.items()}
    for exp, cfg in exps.items():
        if not isinstance(cfg, dict):
            raise SystemExit(f'experiment {exp}: give its settings as "key: value" lines')
        unknown = [str(k) for k in cfg if k not in EXPERIMENT_KEYS]
        if unknown:
            raise SystemExit(f'experiment {exp}: unknown key(s) {", ".join(unknown)}. '
                             f'An experiment has: {", ".join(EXPERIMENT_KEYS)}')
    return {str(k): v for k, v in runs.items()}, exps


def check_experiment_names(exps):
    seen = {}
    for exp in exps:
        if safe(exp) != str(exp):
            raise SystemExit(f'experiment {exp!r}: experiment names may only contain letters, digits, '
                             f'_ - . (the name is used in folder and file names); e.g. {safe(exp)!r}')
        if exp in ('runs', 'references'):
            raise SystemExit(f'an experiment cannot be called "{exp}" (<output_dir>/temp/{exp}/ is used by the pipeline)')
        if (texp(exp) + '_').startswith(RUN_PREFIX):
            raise SystemExit(f'experiment {exp}: experiment names must not start with "{RUN_PREFIX}" '
                             f'(that prefix marks the run-level targets)')
        if texp(exp) in seen:
            raise SystemExit(f'experiments {seen[texp(exp)]} and {exp} give the same target-name prefix '
                             f'{texp(exp)}; rename one of them')
        seen[texp(exp)] = exp


def experiment_dirs(exps):
    """{experiment: its working folder <output_dir>/temp/<experiment>}."""
    return {exp: os.path.join(TEMP_ROOT, exp) for exp in exps}


def results_dir(exp, kind):
    """<output_dir>/results/<experiment>/<kind> (kind: figures or quantity)."""
    return os.path.join(RESULTS_ROOT, exp, kind)


def parse_runs(runs_doc):
    """{run: {'pod5_dir', 'warpdemux_model'}}. Required settings are checked only for the
    pod5_subdirs an experiment uses (add_load); unused runs are skipped."""
    runs = {}
    for name, rc in runs_doc.items():
        if not name or safe(name) != name:
            raise SystemExit(f'run {name!r}: run names may only contain letters, digits, "_", "-" and "."')
        rc = rc or {}
        if not isinstance(rc, dict):
            raise SystemExit(f'run {name}: give its settings ({", ".join(RUN_KEYS)})')
        unknown = [str(k) for k in rc if k not in RUN_KEYS]
        if unknown:
            raise SystemExit(f'run {name}: unknown key(s) {", ".join(unknown)}. A run has: {", ".join(RUN_KEYS)} '
                             f'(pod5_subdir, barcodes and sample names go on the experiments\' samples: entries)')
        runs[name] = {'pod5_dir': None if blank(rc.get('pod5_dir')) else str(rc['pod5_dir']),
                      'warpdemux_model': None if blank(rc.get('warpdemux_model')) else str(rc['warpdemux_model'])}
    return runs


def relative_hint(value, pod5_dir):
    """for an absolute pod5_subdir inside pod5_dir: the relative form to write instead."""
    if pod5_dir and os.path.isabs(value) and os.path.isabs(pod5_dir):
        a, b = os.path.normpath(value), os.path.normpath(pod5_dir)
        if a == b:
            return '; this is pod5_dir itself: leave pod5_subdir blank'
        if os.path.commonpath([a, b]) == b:
            return f'; write it as {os.path.relpath(a, b)!r}'
    return ''


def parse_load(value, where, pod5_dir=None):
    """pod5_subdir: '' for the whole pod5_dir, else a normalised relative sub-path (no '..', not absolute)."""
    if blank(value):
        return ''
    v = str(value).strip()
    norm = os.path.normpath(v)
    if os.path.isabs(v) or norm == '..' or norm.startswith('../') or '..' in norm.split('/'):
        raise SystemExit(f'{where}: pod5_subdir {v!r} must be a sub-folder of the run\'s pod5_dir, given relative to it '
                         f'(no "..", not an absolute path){relative_hint(v, pod5_dir)}')
    return '' if norm == '.' else norm


def parse_samples(exp, cfg, runs):
    """An experiment's samples: -> [{'name', 'run', 'load', 'barcode' (number or None), 'condition'}]."""
    items = cfg.get('samples')
    if not items or not isinstance(items, list):
        raise SystemExit(f'experiment {exp}: "samples:" is required, a list with one entry per sample '
                         f'(sample, run, pod5_subdir, barcode)')
    unclassified = DEMUX['unclassified_name'] if DEMUX['write_unclassified'] else 'unclassified'
    out, seen, used = [], {}, {}
    for i, s in enumerate(items, 1):
        where = f'experiment {exp}, samples entry {i}'
        if not isinstance(s, dict):
            raise SystemExit(f'{where}: give the sample as "key: value" lines')
        if blank(s.get('sample')):
            raise SystemExit(f'{where}: needs "sample:" (the sample name).\n\n' + LAYOUT_HELP)
        unknown = [str(k) for k in s if k not in SAMPLE_KEYS]
        if unknown:
            raise SystemExit(f'{where}: unknown key(s) {", ".join(unknown)}. A sample has: {", ".join(SAMPLE_KEYS)}')
        name = str(s['sample'])
        where = f'experiment {exp}, sample {name}'
        if safe(name) != name:
            raise SystemExit(f'{where}: sample names may only contain letters, digits, "_", "-" and "."')
        if name == unclassified:
            raise SystemExit(f'{where}: "{unclassified}" is reserved for the reads without a barcode')
        if name in seen:
            raise SystemExit(f'experiment {exp}: sample {name} is listed twice (samples entries {seen[name]} and {i})')
        clash = [n for n in seen if tname(n) == tname(name)]
        if clash:
            raise SystemExit(f'experiment {exp}: samples {clash[0]} and {name} give the same target name part '
                             f'{tname(name)!r} ("-" and other characters become "_"); rename one of them')
        seen[name] = i
        if blank(s.get('run')):
            raise SystemExit(f'{where}: needs "run:"')
        run = str(s['run'])
        if run not in runs:
            raise SystemExit(f'{where}: run {run!r} is not listed under runs: (known runs: {", ".join(runs) or "none"})')
        load = parse_load(s.get('pod5_subdir'), where, runs[run]['pod5_dir'])
        number = None if blank(s.get('barcode')) else barcode_number(s['barcode'], where)
        key = (run, load, number)
        if key in used:
            what = (f'barcode {barcode_label(number)} of pod5_subdir {load or "(whole pod5_dir)"}' if number is not None
                    else f'the whole pod5_subdir {load or "(whole pod5_dir)"}')
            raise SystemExit(f'experiment {exp}: samples {used[key]} and {name} are both {what} of run {run}; '
                             f'one physical sample can appear only once per experiment')
        used[key] = name
        condition = name if blank(s.get('condition')) else str(s['condition'])
        out.append({'name': name, 'run': run, 'load': load, 'barcode': number, 'condition': condition})
    return out


def collect_loads(entries, runs):
    """{(run, load): {'barcodes': {number}, 'barcoded': bool, 'id', 'users'}} over all experiments.
    A load is barcoded or not (no mixing); loads of one run may not overlap; load ids and target
    prefixes must be unique."""
    loads = {}
    for exp, es in entries.items():
        for e in es:
            L = loads.setdefault((e['run'], e['load']), {'barcodes': set(), 'unbarcoded': [], 'barcoded_by': []})
            if e['barcode'] is None:
                L['unbarcoded'].append(f'{exp}/{e["name"]}')
            else:
                L['barcodes'].add(e['barcode'])
                L['barcoded_by'].append(f'{exp}/{e["name"]}')
    prefixes = {}
    for (run, load), L in loads.items():
        shown = load or '(whole pod5_dir)'
        if L['unbarcoded'] and L['barcoded_by']:
            raise SystemExit(f'run {run}, pod5_subdir {shown}: used with barcodes ({", ".join(L["barcoded_by"])}) and '
                             f'as a whole folder without barcode ({", ".join(L["unbarcoded"])}); a pod5_subdir is '
                             f'either barcoded or one sample')
        L['barcoded'] = bool(L['barcodes'])
        L['id'] = load_id(load)
        if L['barcoded'] and not runs[run]['warpdemux_model']:
            raise SystemExit(f'run {run}, pod5_subdir {shown}: samples with barcodes need the run\'s "warpdemux_model:"')
        prefix = trun(run, L['id'])
        if prefix in prefixes and prefixes[prefix] != (run, load):
            other = prefixes[prefix]
            raise SystemExit(f'pod5_subdirs {other[1] or "(whole pod5_dir)"} of run {other[0]} and {shown} of run {run} '
                             f'give the same target name prefix {prefix}; rename a folder or a run')
        prefixes[prefix] = (run, load)
    by_run = defaultdict(list)
    for run, load in loads:
        by_run[run].append(load)
    for run, ls in by_run.items():
        for i, a in enumerate(ls):
            for b in ls[i + 1:]:
                if a == '' or b == '' or os.path.commonpath([a, b]) in (a, b):
                    raise SystemExit(f'run {run}: pod5_subdirs {a or "(whole pod5_dir)"} and {b or "(whole pod5_dir)"} '
                                     f'overlap (one folder holds the other), so their pod5 files would be counted '
                                     f'twice; use separate folders, or only the whole pod5_dir')
    return loads


# ---------------------------------------------------------------------------
# stage 1: run-level basecalling (+ demultiplexing), once per used run
# ---------------------------------------------------------------------------
def basecall_run(prefix, run_out, run, pod5_root, files):
    # run: the name used in file names (here <run>_<subdir>)
    """Basecall one run folder in parallel GPU jobs; return the path of
    <run_out>/basecall/<run>.unaligned.bam. pod5 files above dorado.max_pod5_bytes are
    split first (SplitPod5_*), each part is its own job; the other files are
    grouped dorado.files_per_job per job (null = all in one job)."""
    max_bytes = int(DORADO.get('max_pod5_bytes') or 10_000_000_000)
    fraction = float(DORADO.get('size_safety_fraction') or 0.95)
    per_job = DORADO.get('files_per_job')

    check_target_names([pod5_id(pod5_root, f) for f in files if os.path.getsize(f) > max_bytes],
                       f'run {run}: pod5 files under {pod5_root}')
    chunks, pending = [], []
    for f in files:
        size = os.path.getsize(f)
        if size > max_bytes:
            n_parts = math.ceil(size / (max_bytes * fraction))
            file_id = pod5_id(pod5_root, f)
            split = gwf.target_from_template(
                name=f'{prefix}_SplitPod5_{tname(file_id)}',
                template=basecall.split_pod5_by_size(
                    pod5_file=f, file_id=file_id, n_parts=n_parts,
                    out_dir=os.path.join(run_out, 'pod5_parts'), max_bytes=max_bytes,
                    safety_fraction=fraction, tools_script=POD5_TOOLS,
                    conda_env=ENVS['pod5'], options=opts('split_pod5')),
            )
            chunks.extend([p] for p in split.outputs['parts'])
        else:
            pending.append(f)
            if per_job and len(pending) >= per_job:
                chunks.append(pending)
                pending = []
    if pending:
        chunks.append(pending)

    run_bam = os.path.join(run_out, 'basecall', f'{run}.unaligned.bam')
    dorado_args = dict(dorado_bin=DORADO['bin'], model=DORADO['model'],
                       modified_bases=DORADO['modified_bases'], conda_env=ENVS['dorado'],
                       options=opts('basecall', gpu=True),
                       modified_bases_threshold=ROUND1_THRESHOLD)
    if len(chunks) == 1:
        # one chunk: it writes the run BAM itself, no merge step
        gwf.target_from_template(
            name=f'{prefix}_Basecall_chunk000',
            template=basecall.dorado_basecall_chunk(
                run=run, chunk_id='chunk000', pod5_files=chunks[0], out_bam=run_bam, **dorado_args),
        )
        return run_bam

    chunk_bams = []
    for k, chunk in enumerate(chunks):
        t = gwf.target_from_template(
            name=f'{prefix}_Basecall_chunk{k:03d}',
            template=basecall.dorado_basecall_chunk(
                run=run, chunk_id=f'chunk{k:03d}', pod5_files=chunk,
                out_bam=os.path.join(run_out, 'basecall', 'chunks', f'{run}.chunk{k:03d}.unaligned.bam'),
                **dorado_args),
        )
        chunk_bams.append(t.outputs['bam'])
    merged = gwf.target_from_template(
        name=f'{prefix}_MergeBasecalls',
        template=basecall.merge_basecalls(
            bams=chunk_bams, bam_out=run_bam, conda_env=ENVS['dorado'], options=opts('merge_basecalls')),
    )
    return merged.outputs['bam']


def add_load(run, rc, load, L):
    """Run-level targets of one pod5 folder (run + pod5_subdir), under
    <output_dir>/runs/<run>/<subdir>/. Returns ({barcode number or None: unaligned BAM},
    load folder, [raw pod5 files]); None = the whole (unbarcoded) load. L['barcodes'] is the
    union of the folder's barcodes over all experiments."""
    shown = load or '(whole pod5_dir)'
    if not rc['pod5_dir']:
        raise SystemExit(f'run {run}: "pod5_dir:" is required (the run\'s folder)')
    prefix = trun(run, L['id'])
    tag = safe(f'{run}_{L["id"]}')
    load_out = os.path.join(TEMP_ROOT, 'runs', run, L['id'])
    pod5_root = os.path.join(rc['pod5_dir'], load) if load else rc['pod5_dir']
    files = find_pod5(pod5_root, f'run {run}, pod5_subdir {shown}')
    load_bam = basecall_run(prefix, load_out, tag, pod5_root, files)
    if not L['barcoded']:
        return {None: load_bam}, pod5_root, files

    labels = {n: f'bc{n:02d}' for n in sorted(L['barcodes'])}
    unclassified = DEMUX['unclassified_name'] if DEMUX['write_unclassified'] else ''
    split_names = list(labels.values()) + ([unclassified] if unclassified else [])
    common = dict(conda_env=ENVS['warpdemux'], tools_script=POD5_TOOLS)
    # pod5_subdir='' puts the demux / plan files in <load_out>/demux/ and <load_out>/split/plan/
    demux_targets = [
        gwf.target_from_template(
            name=f'{prefix}_Demux_{tname(input_id)}',
            template=demux.barcode_detection(
                pod5_files=fs, pod5_subdir='', input_id=input_id,
                output_dir=load_out, model_name=rc['warpdemux_model'],
                options=opts('demux'), **common),
        )
        for input_id, fs in demux_units(pod5_root)
    ]
    plan = gwf.target_from_template(
        name=f'{prefix}_PlanSplit',
        template=demux.plan_split(
            prediction_tsvs=[t.outputs['barcodes'] for t in demux_targets],
            pod5_subdir='', run_tag=tag, output_dir=load_out,
            barcode_map=labels, samples=split_names, unclassified_name=unclassified,
            min_confidence=DEMUX['min_confidence'],
            options=opts('plan'), **common),
    )
    bams = {}
    for number, label in labels.items():   # unclassified: in the plan, not processed further
        split = gwf.target_from_template(
            name=f'{prefix}_SplitBam_{label}',
            template=basecall.split_bam_by_ids(
                bam_in=load_bam, map_tsv=plan.outputs['maps'][label],
                bam_out=os.path.join(load_out, 'barcodes', f'{tag}_{label}.unaligned.bam'),
                script=SPLIT_BAM, conda_env=ENVS['plot'], options=opts('split_bam')),
        )
        bams[number] = split.outputs['bam']
    return bams, pod5_root, files


# ---------------------------------------------------------------------------
# stage 2: reference transcriptome (2a: transgene isoform discovery)
# ---------------------------------------------------------------------------
def parse_list(value):
    """YAML list, or one comma-separated string -> [str]; blank -> []."""
    if blank(value):
        return []
    items = value if isinstance(value, (list, tuple)) else str(value).split(',')
    return [str(x).strip() for x in items if not blank(x)]


def parse_sample_list(exp, tid, key, value, allowed, allowed_what='samples of this experiment'):
    """A transgene's samples / discovery_samples: YAML list or comma-separated text -> [names];
    errors for a wrong separator, unknown names and duplicates."""
    names = parse_list(value)
    odd = [x for x in names if re.search(r'[\s;|/]', x)]
    if odd:
        raise SystemExit(f'{exp}: transgene {tid} {key}: {odd[0]!r} is not one sample name; separate the '
                         f'sample names with commas (Excel) or write them as a YAML list')
    bad = [x for x in names if x not in allowed]
    if bad:
        raise SystemExit(f'{exp}: transgene {tid} {key}: {", ".join(bad)} '
                         f'{"is not one of the" if len(bad) == 1 else "are not"} {allowed_what}. '
                         f'Known: {", ".join(allowed)}')
    dup = sorted({x for x in names if names.count(x) > 1})
    if dup:
        raise SystemExit(f'{exp}: transgene {tid} {key} lists {", ".join(dup)} twice')
    return names


TRANSGENE_KEYS = ('id', 'fasta', 'gtf', 'samples', 'discover_isoforms', 'discovery_samples')


def parse_transgenes(exp, cfg, sample_names):
    """experiments.yaml transgenes -> [{'id', 'original', 'fasta', 'gtf', 'samples', 'discover',
    'discovery_samples'}]. The id is cleaned (clean_name) like the sequence names of the cleaned
    FASTA/GTF copies; fasta / gtf are the cleaned copies (CleanInput targets).
    samples: the samples that carry the transgene (blank = all samples of the experiment), in sample
    order; only their references contain it. discovery_samples: the samples whose reads the
    isoform discovery uses (blank = the transgene's samples; must be a subset of them)."""
    out, seen = [], {}
    for i, tg in enumerate(cfg.get('transgenes') or [], 1):
        if not isinstance(tg, dict) or blank(tg.get('id')):
            raise SystemExit(f'{exp}: transgenes entry {i} needs an "id:"')
        unknown = [str(k) for k in tg if k not in TRANSGENE_KEYS]
        if unknown:
            raise SystemExit(f'{exp}: transgene {tg["id"]}: unknown key(s) {", ".join(unknown)} (a transgene has '
                             f'{", ".join(TRANSGENE_KEYS)})')
        original = str(tg['id']).strip()
        tid = require_safe(exp, 'transgene id', clean_name(original))
        if '__' in tid:
            raise SystemExit(f'{exp}: transgene id {original!r} (cleaned {tid!r}) must not contain "__" '
                             f'(used for its isoform names)')
        if tid.startswith('_'):
            raise SystemExit(f'{exp}: transgene id {original!r} must not start with "_" (transgenes/_combined, '
                             f'_align, _isoquant hold the files of all transgenes together)')
        if tid in seen:
            if seen[tid] == original:
                raise SystemExit(f'{exp}: transgene {original!r} is listed twice')
            raise SystemExit(f'{exp}: transgene ids {seen[tid]!r} and {original!r} both become {tid!r} '
                             f'(characters outside [A-Za-z0-9_.|] are replaced by "_"); rename one of them')
        seen[tid] = original
        discover = as_bool(tg.get('discover_isoforms') if tg.get('discover_isoforms') is not None else False,
                           f'{exp}: transgene {original} discover_isoforms')
        if discover and blank(tg.get('gtf')):
            raise SystemExit(f'{exp}: transgene {original} has discover_isoforms: yes but no "gtf:" '
                             f'(the annotation IsoQuant extends)')
        carriers = parse_sample_list(exp, original, 'samples', tg.get('samples'), sample_names)
        carriers = [x for x in sample_names if x in carriers] if carriers else list(sample_names)
        if blank(tg.get('fasta')) and len(carriers) < len(sample_names):
            raise SystemExit(f'{exp}: transgene {original} has no "fasta:" (its sequence is taken from '
                             f'transcriptome_fasta, which is in every sample\'s reference), so "samples:" cannot '
                             f'limit it to some samples; give its own fasta or leave samples blank')
        chosen = parse_sample_list(exp, original, 'discovery_samples', tg.get('discovery_samples'), carriers,
                                   allowed_what="transgene's samples (discovery_samples must be a subset of samples)")
        if chosen and not discover:
            raise SystemExit(f'{exp}: transgene {original} has discovery_samples but discover_isoforms: no '
                             f'(discovery_samples chooses the reads of the isoform discovery)')
        fasta = None if blank(tg.get('fasta')) else cleaned_input(exp, tg['fasta'], 'fasta',
                                                                   f'transgene {original} fasta')
        gtf = None if blank(tg.get('gtf')) else cleaned_input(exp, tg['gtf'], 'gtf', f'transgene {original} gtf')
        out.append({'id': tid, 'original': original, 'fasta': fasta, 'gtf': gtf, 'discover': discover,
                    'fasta_src': None if blank(tg.get('fasta')) else tg['fasta'],
                    'samples': carriers,
                    'discovery_samples': [x for x in carriers if x in chosen] if chosen else list(carriers)})
    check_target_names([t['id'] for t in out], f'{exp}: transgene ids')
    return out


def sample_sets(samples, transgenes):
    """{(transgene ids a sample carries): [samples]}, in sample order. One entry when every
    transgene is in every sample (blank samples:)."""
    sets = {}
    for s in samples:
        sets.setdefault(tuple(tg['id'] for tg in transgenes if s in tg['samples']), []).append(s)
    return sets


def set_suffix(tids, n_sets):
    """'' with one transgene set per experiment, else _<hash of the ids>."""
    return '' if n_sets == 1 else '_' + hashlib.sha1(json.dumps(sorted(tids)).encode()).hexdigest()[:8]


def transcript_carriers(exp, names, what, transgenes, samples, tx_src):
    """{name: [samples whose reference holds it]} for config names (mod_transcript_positions
    transcripts, construct targets), matching what each reference contains:
    * a transgene id or one of its discovered isoforms <id>__* -> the transgene's samples;
    * with one transgene set (all samples: blank), BuildTranscriptome adds every record of the transgene
      FASTAs, so another record of such a FASTA (e.g. a multi-construct file) -> every sample; with
      several sets only the transgene ids are added (--only-ids), so other records are in no reference;
    * a sequence of transcriptome_fasta -> every sample.
    A name that is none of these is in no sample's reference -> error. The FASTA headers are compared
    after the clean-up and cached (references/inputs/name_cache.json), so they are read once."""
    by_id = {tg['id']: tg for tg in transgenes}
    out, rest = {}, []
    for n in names:
        tg = by_id.get(n) or (by_id.get(n.split('__', 1)[0]) if '__' in n else None)
        if tg:
            out[n] = list(tg['samples'])
        else:
            rest.append(n)
    cache = os.path.join(inputs_root(), 'name_cache.json')
    if rest and len(sample_sets(samples, transgenes)) == 1:
        for src in dict.fromkeys(tg['fasta_src'] for tg in transgenes if tg['fasta_src']):
            missing = clean_inputs.cached_missing_names(os.path.abspath(os.path.expanduser(str(src))), rest, cache)
            for n in rest:
                if n not in missing:
                    out[n] = list(samples)
            rest = [n for n in rest if n in missing]
            if not rest:
                break
    if rest:
        missing = clean_inputs.cached_missing_names(
            os.path.abspath(os.path.expanduser(str(tx_src))), rest, cache)
        if missing:
            several = len(sample_sets(samples, transgenes)) > 1
            raise SystemExit(f'{exp}: {what} {", ".join(sorted(missing))} '
                             f'{"is" if len(missing) == 1 else "are"} in no sample\'s reference: not a transgene id '
                             f'of this experiment (or its <id>__ isoforms), not a sequence name of '
                             f'transcriptome_fasta {tx_src}' +
                             (' (with transgenes per sample, only the transgene ids of a multi-record transgene '
                              'FASTA are added to the references)' if several else
                              ' and not a record of a transgene FASTA') + ' (names compared after the clean-up)')
        for n in rest:
            out[n] = list(samples)
    return out


ALIGN_REFS = {}     # key of (genome, transgene set) -> alignment FASTA (shared between experiments)


def transgene_align_fasta(exp, tx, transgenes, suffix=''):
    """Path of the genome + transgenes alignment FASTA of a transgene set (all transgenes of an
    experiment, or those a sample carries). dorado aligner (minimap2) takes ONE reference
    file, so the genome is copied once into it together with the transgenes; every use of the same
    genome and the same transgene set (ids + sequence sources) shares one copy,
    <output_dir>/references/transgene_align/<key>/, made by the first experiment that needs it
    (target <exp>_TransgeneAlignRef<suffix>; suffix '' with one set per experiment)."""
    genome = genome_input(exp, 'genome_fasta')
    tgs = sorted(transgenes, key=lambda t: t['id'])
    sources = [(t['id'], t['fasta'] or f'transcriptome:{tx}') for t in tgs]
    key = hashlib.sha1(json.dumps([genome, sources]).encode()).hexdigest()[:12]
    if key not in ALIGN_REFS:
        out_fasta = os.path.join(TEMP_ROOT, 'references', 'transgene_align', key, 'genome_transgenes.fa')
        t = gwf.target_from_template(
            name=f'{texp(exp)}_TransgeneAlignRef{suffix}',
            template=transgene.transgene_align_reference(
                transgenes=tgs, transcriptome_fasta=tx, genome_fasta=genome, script=TG_REFERENCE,
                out_fasta=out_fasta, conda_env=ENVS['plot'], options=opts('transgene_align_ref')),
        )
        ALIGN_REFS[key] = t.outputs['fasta']
    return ALIGN_REFS[key]


def check_genome_for_discovery(exps):
    """genome_fasta (pipeline.yaml) is required when a transgene has discover_isoforms: yes."""
    if PIPE.get('genome_fasta'):
        return
    for exp, cfg in exps.items():
        for tg in cfg.get('transgenes') or []:
            if isinstance(tg, dict) and as_bool(tg.get('discover_isoforms') if tg.get('discover_isoforms') is not None
                                                else False, f'{exp}: transgene discover_isoforms'):
                raise SystemExit(f'experiment {exp}, transgene {tg.get("id")}: discover_isoforms: yes needs '
                                 f'genome_fasta in pipeline.yaml (the discovery aligns the reads against the genome '
                                 f'+ the transgenes)')


def add_reference(exp, cfg, out, samples, transgenes):
    """Experiment reference(s): one per distinct set of transgenes carried by the samples (one set,
    <out>/reference/<exp>_transcriptome.fa, when every transgene is in every sample).
    Returns ({sample: reference FASTA}, {sample: set suffix})."""
    if blank(cfg.get('transcriptome_fasta')):
        raise SystemExit(f'{exp}: "transcriptome_fasta:" is required in experiments.yaml')
    tx = cleaned_input(exp, cfg['transcriptome_fasta'], 'fasta', 'transcriptome_fasta')
    sets = sample_sets(samples, transgenes)
    by_id = {tg['id']: tg for tg in transgenes}

    isoform_fasta = {}          # transgene id -> its discovered isoforms FASTA
    discover = [tg for tg in transgenes if tg['discover']]
    if discover:
        # every read of a sample in a discovery set is aligned once against the genome + the transgenes
        # that sample carries (--secondary=no: its best sequence); primary alignments on the discovery
        # transgenes it is a discovery sample of feed IsoQuant (one run per discovery_samples set),
        # which builds the models per transgene; the other transgenes are decoys
        tgdir = os.path.join(out, 'transgenes')
        ref = gwf.target_from_template(
            name=f'{texp(exp)}_TransgeneRef',
            template=transgene.transgene_reference(
                transgenes=transgenes, transcriptome_fasta=tx, script=TG_REFERENCE,
                out_prefix=os.path.join(tgdir, '_combined', 'transgenes'),
                conda_env=ENVS['plot'], options=opts('transgene_ref')),
        )
        tg_fa = ref.outputs['fasta']

        aligned = {}
        for sample, s in samples.items():
            keep = [tg['id'] for tg in discover if sample in tg['discovery_samples']]
            if not keep:
                continue            # not a discovery sample of any transgene: no TransgeneAlign
            tids = next(k for k, v in sets.items() if sample in v)
            align_fa = transgene_align_fasta(exp, tx, [by_id[t] for t in tids], set_suffix(tids, len(sets)))
            aligned[sample] = gwf.target_from_template(
                name=f'{texp(exp)}_TransgeneAlign_{tname(sample)}',
                template=transgene.align_transgene(
                    sample_name=sample, calls_bam=s['bam'], align_fasta=align_fa,
                    keep=keep, header_fai=ref.outputs['fai'],
                    dorado_bin=DORADO['bin'],
                    mm2_opts='-x splice -k 14 --secondary=no',
                    conda_env=ENVS['dorado'], out_dir=os.path.join(tgdir, '_align'),
                    options=opts('transgene_align')),
            ).outputs['bam']

        # one IsoQuant run per distinct discovery_samples set (transgenes with the same set share it):
        # only the BAMs of those samples go in. The set of all samples keeps the earlier names
        # (TransgeneIsoQuant, transgenes/_isoquant/); other sets get TransgeneIsoQuant_<key>,
        # transgenes/_isoquant_<key>/ (<key>: hash of the sorted sample names; samples.txt lists them)
        groups = {}
        for tg in discover:
            groups.setdefault(tuple(tg['discovery_samples']), []).append(tg)
        split_gtf = {}
        for group_samples, members in groups.items():
            if list(group_samples) == list(samples):
                suffix, ext_gtf = '', os.path.join(tgdir, '_combined', 'transgenes_extended_annotation.gtf')
            else:
                key = hashlib.sha1(','.join(sorted(group_samples)).encode()).hexdigest()[:8]
                suffix = f'_{key}'
                ext_gtf = os.path.join(tgdir, f'_isoquant{suffix}', 'transgenes_extended_annotation.gtf')
            iq = gwf.target_from_template(
                name=f'{texp(exp)}_TransgeneIsoQuant{suffix}',
                template=transgene.isoquant_transgene(
                    transgene_id='transgenes', sample_names=list(group_samples),
                    bams=[aligned[x] for x in group_samples],
                    transgene_fasta=tg_fa, annotation_gtf=ref.outputs['gtf'], run_script=RUN_ISOQUANT,
                    iq=ISO.get('isoquant') or {}, extra_args=TGD.get('isoquant_extra_args') or '',
                    polya_tag=(ISO.get('tables') or {}).get('polya_tag', 'pt'),
                    conda_env=ENVS['isoquant'], out_dir=os.path.join(tgdir, f'_isoquant{suffix}'),
                    extended_gtf=ext_gtf,
                    split={tg['id']: os.path.join(tgdir, tg['id'], f"{tg['id']}_extended_annotation.gtf")
                           for tg in members},
                    options=opts('transgene_isoquant')),
            )
            split_gtf.update(iq.outputs['split'])

    for tg in discover:
        tid = tg['id']
        tdir = os.path.join(out, 'transgenes', tid)
        gtf = split_gtf[tid]
        if TGD.get('run_sqanti3', True):
            qc = gwf.target_from_template(
                name=f'{texp(exp)}_Sqanti3QC_{tname(tid)}',
                template=transgene.sqanti3_qc_novel(
                    extended_gtf=gtf, annotation_gtf=tg['gtf'], genome_fasta=tg_fa,
                    sqanti3_qc=TGD.get('sqanti3_qc') or 'sqanti3_qc.py', conda_env=ENVS['sqanti3'],
                    out_dir=os.path.join(tdir, 'sqanti3_qc'), options=opts('sqanti3_qc')),
            )
            filt = gwf.target_from_template(
                name=f'{texp(exp)}_Sqanti3Filter_{tname(tid)}',
                template=transgene.sqanti3_filter_merge(
                    classification=qc.outputs['classification'], corrected_gtf=qc.outputs['corrected_gtf'],
                    novel_gtf=qc.outputs['novel_gtf'], extended_gtf=gtf,
                    sqanti3_filter=TGD.get('sqanti3_filter') or 'sqanti3_filter.py',
                    conda_env=ENVS['sqanti3'], out_dir=os.path.join(tdir, 'sqanti3_filter'),
                    out_gtf=os.path.join(tdir, f'{tid}_filtered_extended_annotation.gtf'),
                    options=opts('sqanti3_filter')),
            )
            gtf = filt.outputs['gtf']
        isoforms = gwf.target_from_template(
            name=f'{texp(exp)}_TransgeneIsoforms_{tname(tid)}',
            template=transgene.transgene_isoforms(
                transgene_id=tid, gtf=gtf, transgene_fasta=tg_fa, script=TG_ISOFORMS,
                conda_env=ENVS['gffread'], out_dir=tdir, options=opts('transgene_isoforms')),
        )
        isoform_fasta[tid] = isoforms.outputs['fasta']

    # one experiment reference per distinct transgene set (samples with the same set share it)
    refs, suffixes, listing = {}, {}, []
    for tids, members in sets.items():
        suffix = set_suffix(tids, len(sets))
        tgs = [by_id[t] for t in tids]
        transgene_fastas = []
        for tg in tgs:
            if tg['fasta'] and tg['fasta'] not in transgene_fastas:
                transgene_fastas.append(tg['fasta'])
        built = gwf.target_from_template(
            name=f'{texp(exp)}_BuildTranscriptome{suffix}',
            template=reference.build_transcriptome(
                transcriptome_fasta=tx, transgene_fastas=transgene_fastas,
                isoform_fastas=[isoform_fasta[t] for t in tids if t in isoform_fasta],
                required_ids=[tg['id'] for tg in tgs if not tg['fasta']], script=BUILD_TX,
                out_fasta=os.path.join(out, 'reference', f'{exp}_transcriptome{suffix}.fa'),
                conda_env=ENVS['plot'], options=opts('reference'),
                only_ids=list(tids) if len(sets) > 1 else None),
        )
        for m in members:
            refs[m], suffixes[m] = built.outputs['fasta'], suffix
        listing.append(f'{os.path.basename(built.outputs["fasta"])}\t{",".join(tids) or "-"}\t{",".join(members)}\n')
    if len(sets) > 1:
        write_if_changed(os.path.join(out, 'reference', 'reference_sets.tsv'),
                         'reference\ttransgenes\tsamples\n' + ''.join(listing))
    return refs, suffixes


# ---------------------------------------------------------------------------
# stage 3 + 4: alignment, filter, NanoCount
# ---------------------------------------------------------------------------
def add_alignment_and_quant(exp, cfg, out, samples, refs):
    """Each sample is aligned to its own reference (refs: {sample: FASTA}).
    Return ({sample: aligned BAM}, {sample: filter target})."""
    bam_dir = os.path.join(out, 'bam')
    quant_dir = results_dir(exp, 'quantity')
    mm2_opts = (PIPE.get('align') or {}).get('mm2_opts') or '-x map-ont -N 10'
    aligned, filtered, counts = {}, {}, []
    for sample, s in samples.items():
        al = gwf.target_from_template(
            name=f'{texp(exp)}_Align_{tname(sample)}',
            template=align.dorado_align(
                calls_bam=s['bam'], ref_fasta=refs[sample], dorado_bin=DORADO['bin'], mm2_opts=mm2_opts,
                bam_out=os.path.join(bam_dir, f'{exp}_{sample}_aligned.bam'),
                conda_env=ENVS['dorado'], options=opts('align')),
        )
        aligned[sample] = al.outputs['bam']
        filtered[sample] = gwf.target_from_template(
            name=f'{texp(exp)}_Filter_{tname(sample)}',
            template=align.filter_primary_mapped(
                bam_in=al.outputs['bam'], bam_out=os.path.join(bam_dir, f'{exp}_{sample}_merged_filtered.bam'),
                exclude_flags=PIPE['bam_filter']['exclude_flags'],
                conda_env=ENVS['dorado'], options=opts('filter')),
        )
        nc = gwf.target_from_template(
            name=f'{texp(exp)}_NanoCount_{tname(sample)}',
            template=quantify.nanocount(
                bam_in=al.outputs['bam'], out_tsv=os.path.join(quant_dir, f'{exp}_{sample}_nanocount.tsv'),
                extra_args=(PIPE.get('nanocount') or {}).get('extra_args') or '',
                conda_env=ENVS['nanocount'], options=opts('nanocount')),
        )
        counts.append(nc.outputs['tsv'])

    gwf.target_from_template(
        name=f'{texp(exp)}_QuantTable',
        template=quantify.quant_table(
            script=NANOCOUNT_TABLE, samples=list(samples), tsvs=counts,
            out_prefix=os.path.join(quant_dir, f'{exp}_nanocount'),
            conda_env=ENVS['plot'], options=opts('quant_table')),
    )
    return aligned, filtered


# ---------------------------------------------------------------------------
# stage 4b: second basecalling round for the reads on the position transcripts
# ---------------------------------------------------------------------------
def add_round2(exp, cfg, out, samples, refs, filtered, carriers):
    """Re-basecall, per sample, the reads whose round-1 primary alignment is on a
    mod_transcript_positions transcript the sample carries, with --modified-bases-threshold
    dorado.round2.modified_bases_threshold (0: every call is written), align them to the same
    reference and keep the primary alignments on those transcripts.
    Returns ({sample: R2Filter target}, {sample: sample dict with the round-2 pod5 file as its
    pod5 folder}) for the samples that carry a position transcript."""
    positions = parse_positions(cfg, exp)[0]
    r2_dir = os.path.join(out, 'round2')
    bam_dir = os.path.join(out, 'bam_round2')
    mm2_opts = (PIPE.get('align') or {}).get('mm2_opts') or '-x map-ont -N 10'
    r2_filtered, r2_samples = {}, {}
    for sample, s in samples.items():
        transcripts = [t for t in positions if sample in carriers[t]]
        if not transcripts:
            continue
        sdir = os.path.join(r2_dir, sample)
        ids = gwf.target_from_template(
            name=f'{texp(exp)}_R2ReadIds_{tname(sample)}',
            template=round2.round2_read_ids(
                bam_in=filtered[sample].outputs['bam'], ref_fasta=refs[sample], transcripts=transcripts,
                ids_out=os.path.join(sdir, f'{exp}_{sample}.round2_read_ids.txt'),
                conda_env=ENVS['dorado'], options=opts('round2_ids')),
        )
        pod5 = gwf.target_from_template(
            name=f'{texp(exp)}_R2Pod5_{tname(sample)}',
            template=round2.round2_pod5(
                pod5_files=s['pod5_inputs'], ids=ids.outputs['ids'],
                pod5_out=os.path.join(sdir, 'pod5', f'{exp}_{sample}.round2.pod5'),
                conda_env=ENVS['pod5'], options=opts('round2_pod5')),
        )
        calls = gwf.target_from_template(
            name=f'{texp(exp)}_R2Basecall_{tname(sample)}',
            template=basecall.dorado_basecall_chunk(
                run=f'{exp}_{sample}', chunk_id='round2', pod5_files=[pod5.outputs['pod5']],
                dorado_bin=DORADO['bin'], model=DORADO['model'], modified_bases=DORADO['modified_bases'],
                conda_env=ENVS['dorado'], out_bam=os.path.join(sdir, f'{exp}_{sample}.round2.unaligned.bam'),
                options=opts('round2_basecall', gpu=True), modified_bases_threshold=ROUND2_THRESHOLD),
        )
        al = gwf.target_from_template(
            name=f'{texp(exp)}_R2Align_{tname(sample)}',
            template=align.dorado_align(
                calls_bam=calls.outputs['bam'], ref_fasta=refs[sample], dorado_bin=DORADO['bin'],
                mm2_opts=mm2_opts, bam_out=os.path.join(sdir, f'{exp}_{sample}.round2_aligned.bam'),
                conda_env=ENVS['dorado'], options=opts('round2_align')),
        )
        r2_filtered[sample] = gwf.target_from_template(
            name=f'{texp(exp)}_R2Filter_{tname(sample)}',
            template=round2.round2_filter(
                bam_in=al.outputs['bam'], ref_fasta=refs[sample], transcripts=transcripts,
                bam_out=os.path.join(bam_dir, f'{exp}_{sample}_merged_filtered.bam'),
                exclude_flags=PIPE['bam_filter']['exclude_flags'],
                conda_env=ENVS['dorado'], options=opts('filter')),
        )
        r2_samples[sample] = {**s, 'pod5_dir': os.path.dirname(pod5.outputs['pod5']),
                              'pod5_inputs': [pod5.outputs['pod5']]}
    return r2_filtered, r2_samples


# ---------------------------------------------------------------------------
# stage 5a: modkit + coverage / modification figure
# ---------------------------------------------------------------------------
def add_modkit(exp, cfg, out, samples, refs, filtered, carriers):
    """modkit pileups per sample (round-2 BAM, its own reference, its position transcripts), and
    one coverage / modification PDF per position transcript (carriers: {transcript: [samples]})."""
    modkit_dir = os.path.join(out, 'modkit')
    positions = parse_positions(cfg, exp)[0]
    threshold = float((PIPE.get('modkit') or {}).get('filter_threshold', 0.8))
    beds = defaultdict(list)                # sample -> its two BEDs
    for sample in samples:
        transcripts = [t for t in positions if sample in carriers[t]]
        if sample not in filtered or not transcripts:
            continue
        for label, assay in (('PileupM6A', 'm6a'), ('Pileup2O', '2o')):
            beds[sample] += gwf.target_from_template(
                name=f'{texp(exp)}_{label}_{tname(sample)}',
                template=modkit.pileup(
                    assay=assay, bam=filtered[sample].outputs['bam'], fasta_file=refs[sample],
                    transcripts=transcripts, output_dir=modkit_dir, filter_threshold=threshold,
                    conda_env=ENVS['modkit'], options=opts('modkit')),
            ).outputs

    zp = PIPE['zoom_plot']
    for transcript, pos_list in positions.items():
        users = [s for s in carriers[transcript] if s in beds]
        if not users:
            continue
        targets_json = os.path.join(modkit_dir, 'targets', f'{safe(transcript)}.json')
        write_if_changed(targets_json, json.dumps(
            {transcript: {'positions': pos_list, 'samples': users}}, indent=2) + '\n')
        gwf.target_from_template(
            name=f'{texp(exp)}_ZoomPlot_{tname(transcript)}',
            template=modkit.zoom_plot(
                plot_script=ZOOM_SCRIPT, experiment=exp, bed_files=[b for s in users for b in beds[s]],
                targets_json=targets_json,
                out_pdf=os.path.join(results_dir(exp, 'figures'),
                                     f'{exp}_{safe(transcript)}_transcript_modifications_coverage.pdf'),
                min_coverage=zp['min_coverage'], site_filter=zp['site_filter'],
                zoom_window=zp['zoom_window'], conda_env=ENVS['plot'], options=opts('zoom_plot'),
                ref_fastas={s: refs[s] for s in users}),
        )


# ---------------------------------------------------------------------------
# stage 5b: Uncalled4 and the modification-signature figures
# ---------------------------------------------------------------------------
def normalize_comparisons(exp, comparisons):
    """uncalled4.comparisons entries
        - control: <sample>           compared with every sample in tests
          tests: [<sample>, ...]
        - sample: <sample>            one sample on its own (see single_samples)
    -> [{'test': t, 'control': c}, ...]. The test sample is drawn first / in orange, the control
    second / in grey. An entry with one side empty gives single-sample figures (single_samples)."""
    out = []
    for comp in comparisons:
        if not isinstance(comp, dict):
            raise SystemExit(f'{exp}: each uncalled4 comparison is a mapping (control:/tests:, or sample:), got {comp!r}')
        if 'sample' in comp:
            if set(comp) != {'sample'} or not comp['sample']:
                raise SystemExit(f'{exp}: a single-sample entry is only "- sample: <name>", got {comp}')
            continue
        unknown = [str(k) for k in comp if k not in ('control', 'tests')]
        if unknown:
            raise SystemExit(f'{exp}: a comparison has "control:" and "tests:" (or is "- sample: <name>"), '
                             f'not {", ".join(unknown)}')
        if not comp.get('control') and not comp.get('tests'):
            raise SystemExit(f'{exp}: a comparison needs "control:" and/or "tests:", got {comp}')
        if not comp.get('control') or not comp.get('tests'):
            continue
        tests = comp['tests'] if isinstance(comp['tests'], list) else [comp['tests']]
        out.extend({'test': str(t), 'control': str(comp['control'])} for t in tests)
    return out


def single_samples(comparisons):
    """'- sample: <name>' entries of uncalled4.comparisons: samples with no partner that still get
    Uncalled4 and the signature figure on their own (<sample>_modification_signatures.pdf, no p-values).
    Also a control:/tests: entry with one side empty: control without tests -> the control alone,
    tests without control -> each test alone."""
    out = []
    for comp in comparisons:
        if not isinstance(comp, dict):
            continue
        names = []
        if 'sample' in comp:
            names = [comp['sample']]
        elif not comp.get('tests') and comp.get('control'):
            names = [comp['control']]
        elif not comp.get('control') and comp.get('tests'):
            names = comp['tests'] if isinstance(comp['tests'], list) else [comp['tests']]
        out += [str(n) for n in names if str(n) not in out]
    return out


def add_uncalled4(exp, cfg, out, samples, refs, filtered, carriers):
    """Uncalled4 per sample on its own reference (round-2 BAM and pod5 file), per-read current per
    position transcript, the modification-signature figure per position and comparison (a comparison
    uses the mod_transcript_positions transcripts both samples carry), and the per-read current PDF."""
    u4 = cfg.get('uncalled4') or {}
    comparisons = normalize_comparisons(exp, u4.get('comparisons') or [])
    singles = single_samples(u4.get('comparisons') or [])
    positions, site_names = parse_positions(cfg, exp)
    if not comparisons and not singles:
        return
    if not positions:
        raise SystemExit(f'{exp}: uncalled4.comparisons is set but mod_transcript_positions is empty')

    window = u4.get('window') or PIPE['uncalled4']['default_window']
    plot_window = PIPE['uncalled4'].get('plot_window', 5)  # positions on each side in the signature figure
    call_threshold = float((PIPE.get('modkit') or {}).get('filter_threshold', 0.8))
    u4_dir = os.path.join(out, 'uncalled4')
    fig_dir = results_dir(exp, 'figures')
    env = ENVS['uncalled4']

    used = []
    for comp in comparisons:
        for name in [comp['control'], comp['test']]:
            if name not in samples:
                raise SystemExit(f'{exp}: uncalled4 sample {name!r} is not a sample of this experiment. '
                                 f'Known samples: {", ".join(sorted(samples))}')
            if name not in used:
                used.append(name)
    for name in singles:
        if name not in samples:
            raise SystemExit(f'{exp}: uncalled4 sample {name!r} is not a sample of this experiment. '
                             f'Known samples: {", ".join(sorted(samples))}')
        if not any(name in carriers[t] and positions[t] for t in positions):
            raise SystemExit(f'{exp}: uncalled4 sample {name!r} carries no mod_transcript_positions transcript '
                             f'with positions')
        if name not in used:
            used.append(name)

    # one signal alignment per sample (U4Align_: Align_ is the Dorado alignment)
    align_u4 = {}
    for sample in used:
        align_u4[sample] = gwf.target_from_template(
            name=f'{texp(exp)}_U4Align_{tname(sample)}',
            template=uncalled4.uncalled4_align(
                sample_name=sample, bam_in=filtered[sample].outputs['bam'],
                pod5_dir=samples[sample]['pod5_dir'], pod5_inputs=samples[sample]['pod5_inputs'],
                ref_fasta=refs[sample], pore_model=PIPE['uncalled4']['pore_model'],
                out_dir=os.path.join(u4_dir, 'align'), conda_env=env, options=opts('u4_align')),
        )

    # one region per transcript spanning all its positions +/- window (1-based positions, 0-based
    # Uncalled4 coordinates: padded by 1 nt on each side)
    regions = {}
    for transcript, pos_list in positions.items():
        if pos_list:
            start0 = max(min(pos_list) - window - 1, 0)
            regions[transcript] = f'{transcript}:{start0}-{max(pos_list) + window + 1}'

    # per-read TSVs, shared by every comparison a sample is part of
    convert = defaultdict(dict)
    for transcript, region in regions.items():
        for sample in used:
            if sample not in carriers[transcript]:
                continue
            convert[transcript][sample] = gwf.target_from_template(
                name=f'{texp(exp)}_Convert_{tname(transcript)}_{tname(sample)}',
                template=uncalled4.convert_region(
                    sample_name=sample, bam_in=align_u4[sample].outputs['bam'], ref_fasta=refs[sample],
                    region=region,
                    out_tsv=os.path.join(u4_dir, 'convert', f'{safe(transcript)}_{sample}_region.tsv'),
                    conda_env=env, options=opts('stats')),
            ).outputs['tsv']

    def figure(label, test, control, transcript, position):
        return gwf.target_from_template(
            name=f'{texp(exp)}_PlotSignature_{tname(label)}_{tname(transcript)}_{position}',
            template=uncalled4.plot_signature(
                plot_script=SIGNATURE_SCRIPT,
                convert_test_tsv=convert[transcript][test],
                convert_control_tsv=convert[transcript][control] if control else None,
                ref_fasta=refs[test],
                dorado_bam_test=filtered[test].outputs['bam'],
                dorado_bam_control=filtered[control].outputs['bam'] if control else None,
                transcript=transcript, position=position, window=plot_window,
                out_png=os.path.join(u4_dir, 'signature_png', label,
                                     f'{label}_{safe(transcript)}_{position}_signature.png'),
                conda_env=env, options=opts('plot'), test_name=test, control_name=control or '',
                site_name=site_names.get((transcript, position), ''), threshold=call_threshold),
        ).outputs['png']

    def collect(label, pngs):
        gwf.target_from_template(
            name=f'{texp(exp)}_SignaturesPDF_{tname(label)}',
            template=uncalled4.signatures_pdf(
                script=PNGS_TO_PDF, pngs=pngs,
                out_pdf=os.path.join(fig_dir, f'{label}_modification_signatures.pdf'),
                conda_env=env, options=opts('plot')),
        )

    for comp in comparisons:
        test, control = comp['test'], comp['control']
        shared = [t for t in regions if test in carriers[t] and control in carriers[t]]
        if not shared:
            raise SystemExit(f'{exp}: uncalled4 comparison {test} vs {control} has no '
                             f'mod_transcript_positions transcript that both samples carry (their references '
                             f'differ: {", ".join(t for t in regions if test in carriers[t]) or "none"} in {test}; '
                             f'{", ".join(t for t in regions if control in carriers[t]) or "none"} in {control})')
        label = f'{test}_vs_{control}'
        collect(label, [figure(label, test, control, t, p) for t in shared for p in positions[t]])

    for sample in singles:
        collect(sample, [figure(sample, sample, None, t, p)
                         for t in regions if sample in carriers[t] for p in positions[t]])

    # one PDF per experiment: per-read current of every Uncalled4 sample, one page per position.
    # Samples in comparison order (control first, then its tests); each test gets a KS test vs its control.
    ks_pairs = [(comp['test'], comp['control']) for comp in comparisons]
    sites_json = os.path.join(u4_dir, f'{exp}_per_read_sites.json')
    write_if_changed(sites_json, json.dumps([
        {'transcript': t, 'position': p, 'name': site_names.get((t, p), ''),
         'convert': {s: convert[t][s] for s in used if s in convert[t]}}
        for t, pos_list in positions.items() for p in pos_list
    ], indent=2))
    gwf.target_from_template(
        name=f'{texp(exp)}_PerReadCurrentPDF',
        template=uncalled4.per_read_current_pdf(
            script=PER_READ_SCRIPT, samples=used, ks_pairs=ks_pairs, sites_json=sites_json,
            convert_tsvs=[convert[t][s] for t in regions for s in used if s in convert[t]],
            out_pdf=os.path.join(fig_dir, f'{exp}_per_read_current.pdf'),
            conda_env=env, options=opts('plot')),
    )


# ---------------------------------------------------------------------------
# stage 6: isoform tables and figures (IsoQuant)
# ---------------------------------------------------------------------------
def parse_isoform_targets(exp, cfg):
    """isoform_targets -> [{'id' (cleaned like the reference names), 'type'}]."""
    out, seen = [], {}
    for i, t in enumerate(cfg.get('isoform_targets') or [], 1):
        if not isinstance(t, dict) or not t.get('id') or not t.get('type'):
            raise SystemExit(f'{exp}: isoform_targets entry {i} needs "id:" and "type:" (construct or gene)')
        original = str(t['id']).strip()
        tid = require_safe(exp, 'isoform target id', clean_name(original))
        if tid in seen and str(seen[tid]) != original:
            raise SystemExit(f'{exp}: isoform target ids {seen[tid]!r} and {original!r} both become {tid!r} '
                             f'(characters outside [A-Za-z0-9_.|] are replaced by "_"); rename one of them')
        if tid.startswith('_'):
            raise SystemExit(f'{exp}: isoform target id {tid!r} must not start with "_"')
        ttype = str(t['type']).strip().lower()
        if ttype not in ('construct', 'gene'):
            raise SystemExit(f'{exp}: isoform target {tid}: type must be construct or gene, got {t["type"]!r}')
        if tid in seen:
            raise SystemExit(f'{exp}: isoform target {original!r} is listed twice')
        seen[tid] = original
        out.append({'id': tid, 'type': ttype})
    if any(t['type'] == 'gene' for t in out):
        missing = [k for k in ('genome_fasta', 'genome_gtf') if not PIPE.get(k)]
        if missing:
            raise SystemExit(f'{exp}: isoform targets of type gene need {" and ".join(missing)} '
                             f'in pipeline.yaml')
    return out


def add_isoforms(exp, cfg, out, samples, refs, aligned, transgenes, targets, carriers):
    """Isoform plots per target. A construct target uses only the samples that carry it
    (carriers: {construct id: [samples]}); a gene target uses every sample. Each sample's reads come
    from its own main BAM, aligned to its own reference, so the multimapper filter only sees the
    sequences that sample carries."""
    if not targets:
        return
    iso_dir = os.path.join(out, 'isoforms')
    env = ENVS['isoquant']
    tg_gtf = {tg['id']: tg['gtf'] for tg in transgenes if tg['gtf']}
    sel = ISO.get('read_selection') or {}
    tables_cfg = ISO.get('tables') or {}
    users = {t['id']: (list(samples) if t['type'] == 'gene' else carriers[t['id']]) for t in targets}

    genome_fa = genome_gtf = None
    if any(t['type'] == 'gene' for t in targets):
        genome_fa, genome_gtf = genome_input(exp, 'genome_fasta'), genome_input(exp, 'genome_gtf')
    groups, ref_of, gtfs = {}, {}, {}
    for t in targets:
        tid = t['id']
        gene = t['type'] == 'gene'
        # the group (names the target's reads may align to) from the reference of its first sample:
        # the target's sequences are the same in every reference that holds them
        first_ref = refs[users[tid][0]]
        groups[tid] = gwf.target_from_template(
            name=f'{texp(exp)}_IsoformGroup_{tname(tid)}',
            template=isoform.isoform_group(
                target_id=tid, target_type=t['type'], ref_fai=first_ref + '.fai',
                gtf=genome_gtf if gene else None, script=ISO_REF,
                out_txt=os.path.join(iso_dir, '_groups', f'{tid}.txt'),
                conda_env=env, options=opts('isoform_ref')),
        ).outputs['group']
        ref_prefix = os.path.join(iso_dir, tid, 'ref', tid)
        if gene:
            r = gwf.target_from_template(
                name=f'{texp(exp)}_IsoformRef_{tname(tid)}',
                template=isoform.isoform_ref_gene(
                    gene=tid, genome_fasta=genome_fa, genome_gtf=genome_gtf,
                    flank=ISO.get('gene_flank') or 0, script=ISO_REF, out_prefix=ref_prefix,
                    conda_env=env, options=opts('isoform_ref')),
            )
            gtfs[tid] = r.outputs['gtf']
        else:
            r = gwf.target_from_template(
                name=f'{texp(exp)}_IsoformRef_{tname(tid)}',
                template=isoform.isoform_ref_construct(
                    fasta=first_ref, construct=tid, out_fa=ref_prefix + '.fa',
                    conda_env=env, options=opts('isoform_ref')),
            )
            gtfs[tid] = tg_gtf.get(tid)   # the transgene's annotation, or none
        ref_of[tid] = r.outputs['fasta']

    ids = [t['id'] for t in targets]
    extracted = {}
    for sample in samples:
        mine = [tid for tid in ids if sample in users[tid]]
        if not mine:
            continue
        extracted[sample] = gwf.target_from_template(
            name=f'{texp(exp)}_IsoExtract_{tname(sample)}',
            template=isoform.extract_reads(
                sample=sample, bam=aligned[sample], targets=mine, groups=groups,
                outdir=os.path.join(iso_dir, '_reads', sample), script=EXTRACT, sel=sel,
                conda_env=env, options=opts('iso_extract')),
        )

    minimap2_args = ISO.get('minimap2_args') or '-x splice -k 14'
    for tid in ids:
        tdir = os.path.join(iso_dir, tid)
        these = users[tid]
        conditions = {name: samples[name]['condition'] for name in these}
        bams = []
        for sample in these:
            bams.append(gwf.target_from_template(
                name=f'{texp(exp)}_IsoRealign_{tname(tid)}_{tname(sample)}',
                template=isoform.realign(
                    fastq=extracted[sample].outputs['fastqs'][tid], ref=ref_of[tid],
                    bam=os.path.join(tdir, 'aligned', f'{sample}.bam'), minimap2_args=minimap2_args,
                    conda_env=env, options=opts('iso_realign')),
            ).outputs['bam'])
        iq_dir = os.path.join(tdir, 'isoquant')
        iq = gwf.target_from_template(
            name=f'{texp(exp)}_IsoQuant_{tname(tid)}',
            template=isoform.isoquant(
                target=tid, ref=ref_of[tid], gtf=gtfs[tid], bams=bams, labels=list(these),
                outdir=iq_dir, script=RUN_ISOQUANT, iq=ISO.get('isoquant') or {},
                polya_tag=tables_cfg.get('polya_tag', 'pt'), conda_env=env, options=opts('iso_isoquant')),
        )
        gwf.target_from_template(
            name=f'{texp(exp)}_IsoTables_{tname(tid)}',
            template=isoform.tables(
                target=tid, ref=ref_of[tid], samples=list(these), conditions=conditions, bams=bams,
                selections=[extracted[x].outputs['selection'] for x in these],
                isoquant_dir=iq_dir, isoquant_done=iq.outputs['done'], outdir=tdir,
                script=SPLICE_TABLES, t=tables_cfg, conda_env=env, options=opts('iso_report'),
                results_dir=results_dir(exp, 'quantity')),
        )
        gwf.target_from_template(
            name=f'{texp(exp)}_IsoPlots_{tname(tid)}',
            template=isoform.plots(
                target=tid, samples=list(these), conditions=conditions, tables_dir=tdir, outdir=tdir,
                script=PLOT_SPLICING, p=ISO.get('plots') or {},
                min_junction_reads=tables_cfg.get('min_junction_reads', 5), conda_env=env,
                options=opts('iso_report'), results_dir=results_dir(exp, 'figures')),
        )


# ---------------------------------------------------------------------------
# build the DAG: every used run once, then every experiment on its samples
# ---------------------------------------------------------------------------
RUNS_DOC, EXPERIMENTS = load_layout(DOC)
check_experiment_names(EXPERIMENTS)
EXP_DIRS = experiment_dirs(EXPERIMENTS)
check_genome_for_discovery(EXPERIMENTS)
RUNS = parse_runs(RUNS_DOC)
ENTRIES = {exp: parse_samples(exp, cfg, RUNS) for exp, cfg in EXPERIMENTS.items()}
LOADS = collect_loads(ENTRIES, RUNS)
RUN_PREFIXES = [trun(run, L['id']) for (run, load), L in LOADS.items()]

LOAD_BAMS = {}
for (run, load), L in LOADS.items():    # runs / loads no experiment uses get no targets
    LOAD_BAMS[(run, load)] = add_load(run, RUNS[run], load, L)

for exp, cfg in EXPERIMENTS.items():
    out = EXP_DIRS[exp]
    samples = {}
    for e in ENTRIES[exp]:
        bams, folder, files = LOAD_BAMS[(e['run'], e['load'])]
        samples[e['name']] = {'pod5_dir': folder, 'pod5_inputs': files, 'bam': bams[e['barcode']],
                              'condition': e['condition'], 'run': e['run']}
    transgenes = parse_transgenes(exp, cfg, list(samples))
    refs, _ = add_reference(exp, cfg, out, samples, transgenes)
    # which samples' references hold each position transcript / construct target (checked here, at
    # DAG build, so a name in no reference stops with a message instead of a failing job)
    targets = parse_isoform_targets(exp, cfg)
    tx_src = cfg['transcriptome_fasta']
    carriers = transcript_carriers(exp, list(parse_positions(cfg, exp)[0]), 'mod_transcript_positions transcript',
                                   transgenes, samples, tx_src)
    construct_carriers = transcript_carriers(exp, [t['id'] for t in targets if t['type'] == 'construct'],
                                             'isoform target (construct)', transgenes, samples, tx_src)
    aligned, filtered = add_alignment_and_quant(exp, cfg, out, samples, refs)
    # modkit, Uncalled4 and the signature figures read only the round-2 BAMs (and Uncalled4 the
    # round-2 pod5 file); NanoCount and the isoform stage stay on round 1
    filtered_r2, samples_r2 = add_round2(exp, cfg, out, samples, refs, filtered, carriers)
    add_modkit(exp, cfg, out, samples, refs, filtered_r2, carriers)
    add_uncalled4(exp, cfg, out, {**samples, **samples_r2}, refs, filtered_r2, carriers)
    add_isoforms(exp, cfg, out, samples, refs, aligned, transgenes, targets, construct_carriers)

# pipeline_info/: version, config copies, tool versions, conda environments
used_envs = {k: v for k, v in ENVS.items()
             if k != 'warpdemux' or any(L['barcoded'] for L in LOADS.values())}
gwf.target_from_template(
    name='PipelineInfo',
    template=info.pipeline_info(
        pipeline_dir=HERE,
        config_files=sorted(glob.glob(os.path.join(CONFIG_DIR, '*.yaml')) +
                            [f for f in glob.glob(os.path.join(CONFIG_DIR, '*.xlsx'))
                             if not os.path.basename(f).startswith('~$')]),
        envs=used_envs, dorado_bin=DORADO['bin'], dorado_model=DORADO['model'],
        modified_bases=DORADO['modified_bases'], out_dir=INFO_ROOT,
        conda_env=ENVS['dorado'], options=opts('pipeline_info')),
)
