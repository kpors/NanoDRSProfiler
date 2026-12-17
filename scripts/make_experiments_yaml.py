#!/usr/bin/env python3
"""Convert the Excel sample sheet into config/experiments.yaml.

    python scripts/make_experiments_yaml.py --xlsx config/experiments_template.xlsx \\
        --out config/experiments.yaml [--check-paths] [--force] [--pipeline-yaml config/pipeline.yaml]

Reads the sheets runs, experiments, samples, transgenes, mod_positions,
isoform_targets and uncalled4_comparisons (layout: scripts/make_samplesheet_template.py),
checks them, and writes experiments.yaml in the runs: / experiments: layout, with the
same keys and value formats as the commented example in config/experiments.yaml.
Checks (the same rules workflow.py applies):
  * every sheet and column is present; required cells are filled,
  * yes/no columns hold yes or no, positions and windows are whole numbers,
  * run names are unique and file-name safe; a used run has a pod5_dir, and a run with barcoded
    samples has a warpdemux_model (checked only for used runs),
  * experiment names are unique, not "runs" or "references" and do not start with "Run_",
  * every samples row has a sample name (file-name safe, not 'unclassified', unique within its
    experiment also after '-' etc. become '_') and names an experiment and a run of their sheets;
    pod5_subdir (optional) is a relative, possibly nested sub-folder of the run's pod5_dir (no
    '..'); barcode (optional) is WDX_bcNN,
  * a pod5_subdir is either barcoded or used whole (no mixing); within one experiment a (run,
    pod5_subdir, barcode) or a whole pod5_subdir appears once (across experiments it may be shared,
    also under other names); the pod5_subdirs of one run do not overlap (whole pod5_dir + a
    sub-folder, or nested folders),
  * transgene ids, mod_positions transcripts and isoform target ids are cleaned like workflow.py
    does (scripts/clean_inputs.py clean_name: characters outside [A-Za-z0-9_.|] -> '_'; the YAML keeps
    the names as written, a note lists the cleaned names); two different names that give the same
    cleaned name are an error; cleaned transgene ids are file-name safe, contain no '__' and do not
    start with '_'; discover_isoforms = yes needs genome_fasta in pipeline.yaml; samples (optional,
    comma-separated: the samples carrying the transgene; only for a transgene with its own fasta) and
    discovery_samples (optional, comma-separated, a subset of samples; only with discover_isoforms = yes)
    name samples of the experiment, once each, separated by commas,
  * uncalled4 comparison samples are samples of the experiment, and the two samples of a comparison
    carry at least one common mod_positions transcript,
  * --check-paths also: every mod_positions transcript and construct target that is not a transgene
    id is a sequence of transcriptome_fasta (else it is in no sample's reference),
  * --check-paths: the used runs' pod5_dir and pod5_subdir folders, transcriptome_fasta and the
    transgene fasta/gtf files exist.
All problems are reported together, each naming its sheet and row. Runs that no
experiment uses are kept in the YAML (workflow.py skips them) and reported as a note.
An existing --out file is only replaced with --force. Needs openpyxl and pyyaml.
"""
import argparse
import json
import os
import datetime
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_samplesheet_template import SHEETS  # noqa: E402
from clean_inputs import clean_name, header_names  # noqa: E402

READ_NOTES = []

YES = {"yes", "y", "true", "1"}
NO = {"no", "n", "false", "0"}
PLAIN = re.compile(r"^[A-Za-z0-9_./@+=()|~-][A-Za-z0-9_./@+=()|~ ,-]*$")
BARCODE = re.compile(r"WDX_bc(\d+)", re.IGNORECASE)
RUN_PREFIX = "Run_"
UNCLASSIFIED = "unclassified"     # pipeline.yaml demux.unclassified_name (default)


def safe(name):
    """file-name safe, as workflow.py safe()"""
    return ''.join(c if c.isalnum() or c in '_-.' else '_' for c in str(name))


def tname(name):
    """target-name part, as workflow.py tname()"""
    return ''.join(c if (c.isascii() and c.isalnum()) or c in '_.' else '_' for c in str(name))


def texp(exp):
    """target-name prefix, as workflow.py texp()"""
    out = tname(exp)
    return out if out[:1].isalpha() or out[:1] == '_' else '_' + out


# ---------------------------------------------------------------------------
# reading
# ---------------------------------------------------------------------------
class Problems(list):
    def add(self, sheet, row, msg):
        self.append(f"sheet '{sheet}' row {row}: {msg}" if row else f"sheet '{sheet}': {msg}")


def cell_text(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    if isinstance(v, datetime.datetime):
        # a cell Excel turned into a date: write it back as the date the user typed (no " 00:00:00")
        return v.strftime("%Y-%m-%d") if v.time() == datetime.time(0) else v.isoformat(sep="_")
    if isinstance(v, datetime.date):
        return v.strftime("%Y-%m-%d")
    return str(v).strip()


def read_sheets(path, problems):
    """{sheet: [(row number, {column: text})]}"""
    from openpyxl import load_workbook
    wb = load_workbook(path, data_only=True)
    out = {}
    for sheet, cols in SHEETS.items():
        names = [c for c, _, _, _ in cols]
        if sheet not in wb.sheetnames:
            problems.add(sheet, None, "sheet is missing")
            out[sheet] = []
            continue
        rows = list(wb[sheet].iter_rows(values_only=True))
        header = [cell_text(h).lower() for h in (rows[0] if rows else [])]
        missing = [c for c in names if c not in header]
        if missing:
            problems.add(sheet, 1, f"missing column(s): {', '.join(missing)}")
            out[sheet] = []
            continue
        idx = {c: header.index(c) for c in names if c in header}
        data = []
        for n, row in enumerate(rows[1:], 2):
            vals = {c: cell_text(row[idx[c]]) if c in idx and idx[c] < len(row) else "" for c in names}
            if not any(vals.values()):
                continue
            if vals[names[0]].startswith("#"):
                continue
            data.append((n, vals))
        out[sheet] = data
    return out


def yes_no(value, sheet, row, col, problems, default=None):
    v = value.strip().lower()
    if v == "" and default is not None:
        return default
    if v in YES:
        return True
    if v in NO:
        return False
    problems.add(sheet, row, f"{col} must be yes or no, got {value!r}")
    return default if default is not None else False


def whole(value, sheet, row, col, problems, minimum=None):
    try:
        f = float(value)
        if not f.is_integer():
            raise ValueError
        i = int(f)
    except ValueError:
        problems.add(sheet, row, f"{col} must be a whole number, got {value!r}")
        return None
    if minimum is not None and i < minimum:
        problems.add(sheet, row, f"{col} must be >= {minimum}, got {i}")
        return None
    return i


def require(vals, cols, sheet, row, problems):
    ok = True
    for c in cols:
        if not vals[c]:
            problems.add(sheet, row, f"{c} is required")
            ok = False
    return ok


# ---------------------------------------------------------------------------
# building the runs + experiments dicts
# ---------------------------------------------------------------------------
def build(sheets, problems, check_paths=False, genome_fasta="unknown"):
    """-> (runs, experiments, notes)"""
    runs = {}
    for row, v in sheets["runs"]:
        if not require(v, ["run"], "runs", row, problems):     # pod5_dir: only for used runs (below)
            continue
        name = v["run"]
        if safe(name) != name:
            problems.add("runs", row, f"run name {name!r} may only contain letters, digits, _ - .")
            continue
        if name in runs:
            problems.add("runs", row, f"run {name!r} is listed twice (row {runs[name]['row']})")
            continue
        runs[name] = {"row": row, "pod5_dir": v["pod5_dir"] or None,
                      "warpdemux_model": v["warpdemux_model"] or None, "used": False}

    exps, exp_prefixes = {}, {}
    for row, v in sheets["experiments"]:
        if not require(v, ["experiment", "transcriptome_fasta"], "experiments", row, problems):
            continue
        name = v["experiment"]
        if name in exps:
            problems.add("experiments", row, f"experiment {name!r} is listed twice (row {exps[name]['row']})")
            continue
        if safe(name) != name:
            problems.add("experiments", row, f"experiment {name!r} may only contain letters, digits, _ - . "
                                             f"(it is used in folder and file names); e.g. {safe(name)!r}")
            continue
        if name in ("runs", "references"):
            problems.add("experiments", row, f"an experiment cannot be called {name!r} (<output_dir>/temp/{name}/ "
                                             f"is used by the pipeline)")
            continue
        if (texp(name) + "_").startswith(RUN_PREFIX):
            problems.add("experiments", row, f"experiment {name!r} must not start with '{RUN_PREFIX}' (that prefix "
                                             f"marks the run-level targets)")
            continue
        if texp(name) in exp_prefixes:
            problems.add("experiments", row, f"experiments {exp_prefixes[texp(name)]!r} and {name!r} give the same "
                                             f"target-name prefix {texp(name)}; rename one of them")
            continue
        exp_prefixes[texp(name)] = name
        window = whole(v["uncalled4_window"], "experiments", row, "uncalled4_window", problems, 1) \
            if v["uncalled4_window"] else None
        exps[name] = {"row": row, "transcriptome_fasta": v["transcriptome_fasta"], "window": window,
                      "entries": [], "samples": [], "sample_rows": {}, "physical": {},
                      "transgenes": [], "positions": {}, "targets": [], "position_rows": {}, "target_rows": {},
                      "comparisons": [], "comparison_rows": []}
        if check_paths and not os.path.isfile(v["transcriptome_fasta"]):
            problems.add("experiments", row, f"transcriptome_fasta {v['transcriptome_fasta']} is not a file")

    def experiment_of(sheet, row, v):
        if not v["experiment"]:
            problems.add(sheet, row, "experiment is required")
            return None
        if v["experiment"] not in exps:
            problems.add(sheet, row, f"experiment {v['experiment']!r} is not in the experiments sheet")
            return None
        return exps[v["experiment"]]

    loads = {}          # (run, pod5_subdir) -> {"rows_bc": [rows], "rows_whole": [rows]}
    for row, v in sheets["samples"]:
        e = experiment_of("samples", row, v)
        if e is None or not require(v, ["sample", "run"], "samples", row, problems):
            continue
        name, run = v["sample"], v["run"]
        if safe(name) != name:
            problems.add("samples", row, f"sample name {name!r} may only contain letters, digits, _ - .")
            continue
        if name == UNCLASSIFIED:
            problems.add("samples", row, f"'{UNCLASSIFIED}' is reserved for the reads without a barcode")
            continue
        if name in e["samples"]:
            problems.add("samples", row, f"sample {name!r} is listed twice in experiment {v['experiment']} "
                                         f"(row {e['sample_rows'][name]})")
            continue
        clash = [n for n in e["samples"] if tname(n) == tname(name)]
        if clash:
            problems.add("samples", row, f"samples {clash[0]!r} (row {e['sample_rows'][clash[0]]}) and {name!r} of "
                                         f"experiment {v['experiment']} give the same target name part {tname(name)!r} "
                                         f"('-' and other characters become '_'); rename one")
            continue
        if run not in runs:
            problems.add("samples", row, f"run {run!r} is not in the runs sheet")
            continue
        load = v["pod5_subdir"]
        if load:
            norm = os.path.normpath(load)
            if os.path.isabs(load) or ".." in norm.split("/"):
                hint, base = "", runs[run]["pod5_dir"]
                if base and os.path.isabs(load) and os.path.isabs(base):
                    a2, b2 = os.path.normpath(load), os.path.normpath(base)
                    if a2 == b2:
                        hint = "; this is pod5_dir itself: leave pod5_subdir blank"
                    elif os.path.commonpath([a2, b2]) == b2:
                        hint = f"; write it as {os.path.relpath(a2, b2)!r}"
                problems.add("samples", row, f"pod5_subdir {load!r} must be a sub-folder of the run's pod5_dir, given "
                                             f"relative to it (no '..', not an absolute path){hint}")
                continue
            load = "" if norm == "." else norm
        number = None
        if v["barcode"]:
            m = BARCODE.fullmatch(v["barcode"])
            if not m:
                problems.add("samples", row, f"barcode {v['barcode']!r} is not a WarpDemuX barcode name; write it as "
                                             f"WDX_bc<number>, e.g. WDX_bc03")
                continue
            number = int(m.group(1))
        key = (run, load, number)
        if key in e["physical"]:
            what = (f"barcode WDX_bc{number:02d} of pod5_subdir {load or '(whole pod5_dir)'}" if number is not None
                    else f"the whole pod5_subdir {load or '(whole pod5_dir)'}")
            problems.add("samples", row, f"samples {e['physical'][key][0]!r} (row {e['physical'][key][1]}) and {name!r} "
                                         f"are both {what} of run {run}; one physical sample can appear only once "
                                         f"per experiment")
            continue
        e["physical"][key] = (name, row)
        runs[run]["used"] = True
        L = loads.setdefault((run, load), {"rows_bc": [], "rows_whole": []})
        L["rows_bc" if number is not None else "rows_whole"].append(row)
        entry = {"sample": name, "run": run}
        if load:
            entry["pod5_subdir"] = load
        if number is not None:
            entry["barcode"] = v["barcode"]
        if v["condition"]:
            entry["condition"] = v["condition"]
        e["samples"].append(name)
        e["sample_rows"][name] = row
        e["entries"].append(entry)

    for name, e in exps.items():
        if not e["entries"]:
            problems.add("experiments", e["row"], f"experiment {name!r} has no rows in the samples sheet")

    # pod5_subdirs: barcoded or whole, not both; those of one run must not overlap; prefixes unique
    prefixes = {}
    for (run, load), L in loads.items():
        shown = load or "(whole pod5_dir)"
        if L["rows_bc"] and L["rows_whole"]:
            problems.add("samples", max(L["rows_bc"] + L["rows_whole"]),
                         f"run {run}, pod5_subdir {shown}: used with barcodes (rows {', '.join(map(str, L['rows_bc']))}) "
                         f"and as a whole folder without barcode (rows {', '.join(map(str, L['rows_whole']))}); a "
                         f"pod5_subdir is either barcoded or one sample")
        if L["rows_bc"] and not runs[run]["warpdemux_model"]:
            problems.add("runs", runs[run]["row"], f"warpdemux_model is required: pod5_subdir {shown} of run {run} has "
                                                   f"samples with barcodes (samples rows "
                                                   f"{', '.join(map(str, L['rows_bc']))})")
        lid = "all" if not load else safe(load.replace("/", "__"))
        prefix = texp(f"{RUN_PREFIX}{run}_{lid}")
        if prefix in prefixes and prefixes[prefix] != (run, load):
            o = prefixes[prefix]
            problems.add("samples", min(L["rows_bc"] + L["rows_whole"]),
                         f"pod5_subdirs {o[1] or '(whole pod5_dir)'} of run {o[0]} and {shown} of run {run} give the "
                         f"same target name prefix {prefix}; rename a folder or a run")
        prefixes[prefix] = (run, load)
    by_run = {}
    for run, load in loads:
        by_run.setdefault(run, []).append(load)
    for run, ls in by_run.items():
        for i, a in enumerate(ls):
            for b in ls[i + 1:]:
                if a == "" or b == "" or os.path.commonpath([a, b]) in (a, b):
                    rows = loads[(run, b)]["rows_bc"] + loads[(run, b)]["rows_whole"]
                    problems.add("samples", min(rows), f"run {run}: pod5_subdirs {a or '(whole pod5_dir)'} and "
                                                       f"{b or '(whole pod5_dir)'} overlap (one folder holds the other), "
                                                       f"so their pod5 files would be counted twice")

    # like workflow.py: the run settings are only required (and checked) for runs an experiment uses
    for name, r in runs.items():
        if not r["used"]:
            continue
        if not r["pod5_dir"]:
            problems.add("runs", r["row"], f"pod5_dir is required (run {name} is used by an experiment)")
            continue
        if check_paths and not os.path.isdir(r["pod5_dir"]):
            problems.add("runs", r["row"], f"pod5_dir {r['pod5_dir']} is not a folder")
        for (run, load), L in loads.items():
            if run == name and load and check_paths and os.path.isdir(r["pod5_dir"]) \
                    and not os.path.isdir(os.path.join(r["pod5_dir"], load)):
                problems.add("samples", min(L["rows_bc"] + L["rows_whole"]),
                             f"pod5_subdir folder {os.path.join(r['pod5_dir'], load)} does not exist")

    cleaned_notes = []

    def cleaned(sheet, row, what, name):
        c = clean_name(name.strip())
        if c != name:
            cleaned_notes.append(f"sheet '{sheet}' row {row}: {what} {name!r} is used as {c!r} (characters outside "
                                 f"[A-Za-z0-9_.|] -> '_', as in the pipeline's cleaned reference copies)")
        return c

    for row, v in sheets["transgenes"]:
        e = experiment_of("transgenes", row, v)
        if e is None or not require(v, ["id"], "transgenes", row, problems):
            continue
        tid = clean_name(v["id"])
        if safe(tid) != tid:
            problems.add("transgenes", row, f"transgene id {v['id']!r} (cleaned {tid!r}) may only contain letters, "
                                            f"digits, _ - .")
            continue
        if "__" in tid:
            problems.add("transgenes", row, f"transgene id {v['id']!r} (cleaned {tid!r}) must not contain '__' "
                                            f"(used for its isoform names)")
            continue
        if tid.startswith("_"):
            problems.add("transgenes", row, f"transgene id {v['id']!r} must not start with '_' (transgenes/_combined, "
                                            f"_align, _isoquant hold the files of all transgenes together)")
            continue
        same = [t for t in e["transgenes"] if clean_name(t["id"]) == tid]
        if same and same[0]["id"] == v["id"]:
            problems.add("transgenes", row, f"transgene {v['id']!r} is listed twice (row {same[0]['row']})")
            continue
        if same:
            problems.add("transgenes", row, f"transgene ids {same[0]['id']!r} (row {same[0]['row']}) and {v['id']!r} "
                                            f"both become {tid!r} (characters outside [A-Za-z0-9_.|] -> '_'); "
                                            f"rename one")
            continue
        clash = [t for t in e["transgenes"] if tname(clean_name(t["id"])) == tname(tid)]
        if clash:
            problems.add("transgenes", row, f"transgene ids {clash[0]['id']!r} (row {clash[0]['row']}) and {v['id']!r} "
                                            f"give the same target name part {tname(tid)!r} ('-' and other "
                                            f"characters become '_'); rename one")
            continue
        cleaned("transgenes", row, "transgene id", v["id"])
        discover = yes_no(v["discover_isoforms"], "transgenes", row, "discover_isoforms", problems, default=False)
        if discover and not v["gtf"]:
            problems.add("transgenes", row, "gtf is required when discover_isoforms = yes")
        if discover and not genome_fasta:
            problems.add("transgenes", row, "discover_isoforms = yes needs genome_fasta in pipeline.yaml (the discovery "
                                            "aligns the reads against the genome + the transgenes)")
        carriers = sample_list(v["samples"], "samples", e["samples"], f"samples of experiment {v['experiment']}",
                               row, problems)
        if carriers and not v["fasta"] and set(carriers) != set(e["samples"]):
            problems.add("transgenes", row, "samples can only limit a transgene with its own fasta (one taken from "
                                            "transcriptome_fasta is in every sample's reference)")
        chosen = sample_list(v["discovery_samples"], "discovery_samples", carriers or e["samples"],
                             "transgene's samples (discovery_samples must be a subset of samples)" if carriers
                             else f"samples of experiment {v['experiment']}", row, problems)
        if chosen and not discover:
            problems.add("transgenes", row, "discovery_samples is only used with discover_isoforms = yes")
        for col in ("fasta", "gtf"):
            if check_paths and v[col] and not os.path.isfile(v[col]):
                problems.add("transgenes", row, f"{col} {v[col]} is not a file")
        e["transgenes"].append({"id": v["id"], "fasta": v["fasta"] or None, "gtf": v["gtf"] or None,
                                "samples": carriers or None,
                                "discover_isoforms": discover, "discovery_samples": chosen or None, "row": row})

    for row, v in sheets["mod_positions"]:
        e = experiment_of("mod_positions", row, v)
        if e is None or not require(v, ["transcript", "position"], "mod_positions", row, problems):
            continue
        pos = whole(v["position"], "mod_positions", row, "position", problems, 1)
        if pos is None:
            continue
        c = clean_name(v["transcript"])
        other = [t for t in e["positions"] if clean_name(t) == c and t != v["transcript"]]
        if other:
            problems.add("mod_positions", row, f"transcripts {other[0]!r} and {v['transcript']!r} both become {c!r} "
                                               f"(characters outside [A-Za-z0-9_.|] -> '_'); write one name")
            continue
        if v["transcript"] not in e["positions"]:
            cleaned("mod_positions", row, "transcript", v["transcript"])
        e["position_rows"].setdefault(v["transcript"], row)
        plist = e["positions"].setdefault(v["transcript"], [])
        if any(p == pos for p, _ in plist):
            problems.add("mod_positions", row, f"position {pos} of {v['transcript']} is listed twice")
            continue
        plist.append((pos, v["name"]))

    for row, v in sheets["isoform_targets"]:
        e = experiment_of("isoform_targets", row, v)
        if e is None or not require(v, ["id", "type"], "isoform_targets", row, problems):
            continue
        t = v["type"].lower()
        if t not in ("construct", "gene"):
            problems.add("isoform_targets", row, f"type must be construct or gene, got {v['type']!r}")
            continue
        if any(x["id"] == v["id"] for x in e["targets"]):
            problems.add("isoform_targets", row, f"isoform target {v['id']!r} is listed twice")
            continue
        c = clean_name(v["id"])
        other = [x["id"] for x in e["targets"] if clean_name(x["id"]) == c]
        if other:
            problems.add("isoform_targets", row, f"isoform target ids {other[0]!r} and {v['id']!r} both become {c!r} "
                                                 f"(characters outside [A-Za-z0-9_.|] -> '_'); rename one")
            continue
        if safe(c) != c or c.startswith("_"):
            problems.add("isoform_targets", row, f"isoform target id {v['id']!r} (cleaned {c!r}) may only contain "
                                                 f"letters, digits, _ - . and must not start with '_'")
            continue
        cleaned("isoform_targets", row, "isoform target id", v["id"])
        e["targets"].append({"id": v["id"], "type": t})
        e["target_rows"][v["id"]] = row

    for row, v in sheets["uncalled4_comparisons"]:
        e = experiment_of("uncalled4_comparisons", row, v)
        if e is None:
            continue
        if not v["control"] and not v["tests"]:
            problems.add("uncalled4_comparisons", row, "control and tests are both blank (one blank = single-sample "
                                                       "signature_v2 figures)")
            continue
        tests = [t.strip() for t in (v["tests"] or "").split(",") if t.strip()]
        bad = [s for s in ([v["control"]] if v["control"] else []) + tests if s not in e["samples"]]
        if bad:
            problems.add("uncalled4_comparisons", row,
                         f"sample(s) {', '.join(bad)} are not samples of experiment {v['experiment']} "
                         f"(known: {', '.join(e['samples'])})")
            continue
        # tests blank: the sample on its own (single-sample signature_v2 figure, no comparison)
        # one side blank: each named sample on its own (single-sample signature_v2 figure, no comparison)
        if v["control"] and tests:
            e["comparisons"].append({"control": v["control"], "tests": tests})
            e["comparison_rows"].append(row)
        else:
            for name in ([v["control"]] if v["control"] else tests):
                e["comparisons"].append({"sample": name})
                e["comparison_rows"].append(row)

    check_carriers(exps, problems, check_paths)
    for name, e in exps.items():
        if e["comparisons"] and not e["positions"]:
            for crow in e["comparison_rows"]:
                problems.add("uncalled4_comparisons", crow,
                             f"experiment {name!r} (experiments sheet row {e['row']}) has no rows in mod_positions; "
                             f"an Uncalled4 comparison needs at least one position")
    notes = [f"run {n} (runs sheet row {r['row']}) is not used by any experiment; workflow.py skips it"
             for n, r in runs.items() if not r["used"]]
    return runs, exps, READ_NOTES + notes + cleaned_notes


def sample_list(text, col, allowed, allowed_what, row, problems):
    """A comma-separated samples / discovery_samples cell -> [names] (problems for a wrong separator,
    unknown names and duplicates, with sheet + row)."""
    names = [x.strip() for x in text.split(",") if x.strip()]
    odd = [x for x in names if re.search(r"[\s;|/]", x)]
    if odd:
        problems.add("transgenes", row, f"{col}: {odd[0]!r} is not one sample name; separate sample names with commas")
        return []
    bad = [x for x in names if x not in allowed]
    if bad:
        problems.add("transgenes", row, f"{col} {', '.join(bad)} {'is not one of the' if len(bad) == 1 else 'are not'} "
                                        f"{allowed_what} (known: {', '.join(allowed)})")
    dup = sorted({x for x in names if names.count(x) > 1})
    if dup:
        problems.add("transgenes", row, f"{col} lists {', '.join(dup)} twice")
    return [x for x in names if x in allowed and x not in dup] if not (bad or dup) else []


def check_carriers(exps, problems, check_paths):
    """Per-sample transgenes (as workflow.py): a mod_positions transcript or construct target is in the
    references of its transgene's samples (a transgene id or <id>__ isoform), else in every reference if
    it is a transcriptome sequence (checked against transcriptome_fasta with --check-paths). An Uncalled4
    comparison needs a mod_positions transcript that both samples carry."""
    names_cache = {}
    for name, e in exps.items():
        by_id = {clean_name(t["id"]): (t["samples"] or e["samples"]) for t in e["transgenes"]}

        def carriers(n):
            c = clean_name(n)
            if c in by_id:
                return by_id[c]
            if "__" in c and c.split("__", 1)[0] in by_id:
                return by_id[c.split("__", 1)[0]]
            return None

        tx = e["transcriptome_fasta"]
        if check_paths and os.path.isfile(tx) and tx not in names_cache:
            names_cache[tx] = set(header_names(tx))
        known = names_cache.get(tx)
        # one transgene set (no samples column used): every record of the transgene FASTAs is added to the
        # reference, as workflow.py does; with transgenes per sample only the transgene ids are
        one_set = all(not t["samples"] or set(t["samples"]) == set(e["samples"]) for t in e["transgenes"])
        if known is not None and one_set:
            known = set(known)
            for t in e["transgenes"]:
                if t["fasta"] and os.path.isfile(t["fasta"]):
                    if t["fasta"] not in names_cache:
                        names_cache[t["fasta"]] = set(header_names(t["fasta"]))
                    known |= names_cache[t["fasta"]]
        where = {}
        for t, row in e["position_rows"].items():
            c = carriers(t)
            if c is None and known is not None and clean_name(t) not in known:
                problems.add("mod_positions", row, f"transcript {t!r} is in no sample's reference: not a transgene id "
                                                   f"of experiment {name}, not a sequence of {tx}" +
                                                   (" and not a record of a transgene FASTA" if one_set else
                                                    " (with transgenes per sample only transgene ids are added)"))
            where[t] = c if c is not None else e["samples"]
        for x in e["targets"]:
            if x["type"] != "construct" or carriers(x["id"]) is not None or known is None:
                continue
            if clean_name(x["id"]) not in known:
                problems.add("isoform_targets", e["target_rows"][x["id"]],
                             f"construct {x['id']!r} is in no sample's reference: not a transgene id of experiment "
                             f"{name}, not a sequence of {tx}" +
                             (" and not a record of a transgene FASTA" if one_set else
                              " (with transgenes per sample only transgene ids are added)"))
        for comp, crow in zip(e["comparisons"], e["comparison_rows"]):
            if "sample" in comp:
                if where and not [t for t, c in where.items() if comp["sample"] in c]:
                    problems.add("uncalled4_comparisons", crow,
                                 f"{comp['sample']} carries no mod_positions transcript")
                continue
            for test in comp["tests"]:
                if where and not [t for t, c in where.items() if comp["control"] in c and test in c]:
                    problems.add("uncalled4_comparisons", crow,
                                 f"{comp['control']} and {test} carry no common mod_positions transcript (their "
                                 f"transgenes differ; the transcriptome transcripts are in every sample)")


# ---------------------------------------------------------------------------
# writing
# ---------------------------------------------------------------------------
def scalar(v):
    """YAML scalar text: plain when it reads back as the same string, else double-quoted."""
    import yaml
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, int):
        return str(v)
    s = str(v)
    if PLAIN.match(s) and not s.endswith(" ") and ": " not in s and " #" not in s:
        try:
            if yaml.safe_load(f"k: {s}") == {"k": s}:
                return s
        except yaml.YAMLError:
            pass
    return json.dumps(s)


def field(indent, k, v):
    """'  key: value' or '  key:' for empty values."""
    s = scalar(v)
    return f"{' ' * indent}{k}:{' ' + s if s else ''}"


def to_yaml(runs, exps, source):
    lines = [
        f"# Generated from {os.path.basename(source)} by scripts/make_experiments_yaml.py.",
        "# Edit the Excel sheet and convert again (--force), or edit this file by hand.",
        "# The keys are explained in the commented example that comes with the pipeline",
        "# (config/experiments.yaml in the pipeline folder, and README.md).",
        "",
        "runs:",
    ]
    for name, r in runs.items():
        lines.append(f"  {scalar(name)}:")
        lines.append(field(4, "pod5_dir", r["pod5_dir"]))
        lines.append(field(4, "warpdemux_model", r["warpdemux_model"]))
    lines += ["", "experiments:"]
    for name, e in exps.items():
        lines.append(f"  {scalar(name)}:")
        lines.append(field(4, "transcriptome_fasta", e["transcriptome_fasta"]))
        lines.append("    samples:")
        for s in e["entries"]:
            lines.append(f"      - sample: {scalar(s['sample'])}")
            for k in ("run", "pod5_subdir", "barcode", "condition"):
                if k in s:
                    lines.append(field(8, k, s[k]))
        if e["transgenes"]:
            lines.append("    transgenes:")
            for t in e["transgenes"]:
                lines.append(f"      - id: {scalar(t['id'])}")
                if t["fasta"]:
                    lines.append(field(8, "fasta", t["fasta"]))
                if t["gtf"]:
                    lines.append(field(8, "gtf", t["gtf"]))
                if t["samples"]:
                    lines.append("        samples:")
                    lines += [f"          - {scalar(x)}" for x in t["samples"]]
                lines.append(field(8, "discover_isoforms", t["discover_isoforms"]))
                if t["discovery_samples"]:
                    lines.append("        discovery_samples:")
                    lines += [f"          - {scalar(x)}" for x in t["discovery_samples"]]
        else:
            lines.append("    transgenes:")
        if e["positions"]:
            lines.append("    mod_transcript_positions:")
            for transcript, plist in e["positions"].items():
                lines.append(f"      {scalar(transcript)}:")
                for pos, label in plist:
                    lines.append(f"        - {pos}: {scalar(label)}" if label else f"        - {pos}")
        else:
            lines.append("    mod_transcript_positions:")
        lines.append("    uncalled4:")
        if e["window"] is not None:
            lines.append(f"      window: {e['window']}")
        if e["comparisons"]:
            lines.append("      comparisons:")
            for c in e["comparisons"]:
                if "sample" in c:
                    lines.append(f"        - sample: {scalar(c['sample'])}   # single sample: signature_v2 only")
                    continue
                lines.append(f"        - control: {scalar(c['control'])}")
                lines.append("          tests:")
                lines += [f"            - {scalar(t)}" for t in c["tests"]]
        else:
            lines.append("      comparisons: []")
        if e["targets"]:
            lines.append("    isoform_targets:")
            for t in e["targets"]:
                lines.append(f"      - id: {scalar(t['id'])}")
                lines.append(f"        type: {t['type']}")
        else:
            lines.append("    isoform_targets:")
        lines.append("")
    return "\n".join(lines)


def expected_dict(runs, exps):
    """What yaml.safe_load of the written file must give (self-check)."""
    out_runs = {}
    for name, r in runs.items():
        out_runs[name] = {"pod5_dir": r["pod5_dir"], "warpdemux_model": r["warpdemux_model"]}
    out = {}
    for name, e in exps.items():
        u4 = {"comparisons": [{"sample": c["sample"]} if "sample" in c else {"control": c["control"], "tests": c["tests"]}
                              for c in e["comparisons"]]}
        if e["window"] is not None:
            u4 = {"window": e["window"], **u4}
        out[name] = {
            "transcriptome_fasta": e["transcriptome_fasta"],
            "samples": [dict(s) for s in e["entries"]],
            "transgenes": [{k: v for k, v in t.items() if v is not None and k != "row"} for t in e["transgenes"]] or None,
            "mod_transcript_positions": {t: [{p: n} if n else p for p, n in pl]
                                         for t, pl in e["positions"].items()} or None,
            "uncalled4": u4,
            "isoform_targets": e["targets"] or None,
        }
    return {"runs": out_runs, "experiments": out}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--xlsx", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--check-paths", action="store_true", help="check that files and folders exist")
    p.add_argument("--force", action="store_true", help="overwrite --out if it exists")
    p.add_argument("--pipeline-yaml", default=None,
                   help="pipeline.yaml (for genome_fasta; default: pipeline.yaml next to --out if there is one, else "
                        "the pipeline's config/pipeline.yaml)")
    a = p.parse_args()
    if a.pipeline_yaml is None:
        here = os.path.join(os.path.dirname(os.path.abspath(a.out)), "pipeline.yaml")
        a.pipeline_yaml = here if os.path.exists(here) else os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "config", "pipeline.yaml")
    import yaml
    try:
        with open(a.pipeline_yaml) as fh:
            pipe_doc = yaml.safe_load(fh)
        genome_fasta = pipe_doc.get("genome_fasta")
    except (OSError, AttributeError, yaml.YAMLError) as err:
        sys.exit(f"ERROR: cannot read {a.pipeline_yaml} ({err}); give --pipeline-yaml")

    if os.path.exists(a.out) and not a.force:
        sys.exit(f"ERROR: {a.out} exists; use --force to overwrite it")
    problems = Problems()
    sheets = read_sheets(a.xlsx, problems)
    runs, exps, notes = (build(sheets, problems, a.check_paths, genome_fasta)
                         if not problems else ({}, {}, []))
    if not problems and not runs:
        problems.add("runs", None, "no runs")
    if not problems and not exps:
        problems.add("experiments", None, "no experiments")
    if problems:
        # (not the "run ... is not used" notes: with problems, rows may have been skipped)
        for n in READ_NOTES + [n for n in notes if n not in READ_NOTES and "is not used by any" not in n]:
            print(f"note: {n}")
        sys.exit("ERROR: the sample sheet has problems:\n  " + "\n  ".join(problems))

    text = to_yaml(runs, exps, a.xlsx)
    if yaml.safe_load(text) != expected_dict(runs, exps):
        sys.exit("ERROR: internal check failed: the YAML does not read back as the sample sheet")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out + ".tmp", "w") as fh:
        fh.write(text)
    os.replace(a.out + ".tmp", a.out)
    for n in notes:
        print(f"note: {n}")
    print(f"wrote {a.out}: {len(runs)} run(s), {len(exps)} experiment(s): " +
          ", ".join(f"{n} ({len(e['samples'])} samples)" for n, e in exps.items()))


if __name__ == "__main__":
    main()
