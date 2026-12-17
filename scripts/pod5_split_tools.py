#!/usr/bin/env python
"""
pod5 and WarpDemuX helpers of NanoDRSProfiler.

Sub-commands
------------
collect     Merge WarpDemuX predictions/*.csv.gz of one run folder into one TSV.
plan        Assign every read of a run folder to its sample, from the collected WarpDemuX
            tables (and failed_reads -> unclassified). Writes one read_id->filename table
            per sample plus summary tables. The pod5 files are not read: SplitBam only
            uses the read ids. Reads of a predicted barcode not in --barcode-map (e.g.
            barcodes no experiment uses) go to the unclassified table with a warning; a
            sample table whose content did not change keeps its file and mtime, so the
            steps reading it stay up to date.
split-size  Split ONE large pod5 file into exactly N parts of about equal size
            (greedy: largest read first, into the part with the fewest bytes),
            write them with `pod5 subset`, check every read is written exactly
            once and every part is <= --max-bytes, and write a manifest.

Only needs the `pod5` Python package.
"""
import argparse
import csv
import filecmp
import glob
import gzip
import os
import sys
import uuid
from collections import Counter, OrderedDict

NOISE_LABEL = -1


# --------------------------------------------------------------------------
# small utilities
# --------------------------------------------------------------------------
def atomic_open(path):
    """Write to path.tmp; caller renames with os.replace() when done."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    return open(path + '.tmp', 'w', newline='')


def finish(path):
    os.replace(path + '.tmp', path)


def finish_if_changed(path, not_older_than):
    """Like finish(), but keep the existing file -- and its mtime -- when the new content is
    identical and the file is not older than `not_older_than` (the newest input's mtime).
    gwf then sees the targets that read the file as up to date. A file older than the inputs
    is replaced, otherwise the writing step itself would always look out of date.
    Returns True if the file was (re)written."""
    tmp = path + '.tmp'
    if (os.path.exists(path) and os.path.getmtime(path) >= not_older_than
            and filecmp.cmp(tmp, path, shallow=False)):
        os.remove(tmp)
        return False
    os.replace(tmp, path)
    return True


# --------------------------------------------------------------------------
# collect
# --------------------------------------------------------------------------
def cmd_collect(a):
    run_dirs = sorted(glob.glob(os.path.join(a.demux_dir, 'warpdemux_*')))
    run_dirs = [d for d in run_dirs if os.path.isdir(d)]
    if len(run_dirs) != 1:
        sys.exit(f'ERROR: expected exactly one warpdemux_* run folder in {a.demux_dir}, '
                 f'found {len(run_dirs)}: {run_dirs}')
    pred_files = sorted(glob.glob(os.path.join(run_dirs[0], 'predictions', '*.csv.gz')))
    fail_files = sorted(glob.glob(os.path.join(run_dirs[0], 'failed_reads', '*.csv.gz')))
    if not pred_files and not fail_files:
        sys.exit(f'ERROR: no prediction or failed_reads files in {run_dirs[0]}')

    header, n = None, 0
    with atomic_open(a.out) as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n')
        for f in pred_files:
            with gzip.open(f, 'rt', newline='') as fi:
                r = csv.reader(fi)
                h = next(r, None)
                if h is None:
                    continue
                h[0] = h[0].lstrip('#')
                if header is None:
                    header = h
                    w.writerow(header)
                elif h != header:
                    sys.exit(f'ERROR: inconsistent header in {f}')
                for row in r:
                    w.writerow(row)
                    n += 1
        if header is None:  # all reads failed -> still emit a valid (empty) table
            w.writerow(['read_id', 'predicted_barcode', 'confidence_score'])
    finish(a.out)

    n_fail = 0
    for f in fail_files:
        with gzip.open(f, 'rt') as fi:
            n_fail += max(sum(1 for _ in fi) - 1, 0)
    print(f'[collect] {len(pred_files)} prediction files, {n} classified reads, '
          f'{n_fail} reads failed adapter detection -> {a.out}')


# --------------------------------------------------------------------------
# plan
# --------------------------------------------------------------------------
def parse_barcode_map(items):
    """'3=Sample_A' ... -> {3: 'Sample_A'}"""
    m = OrderedDict()
    for it in items:
        k, v = it.split('=', 1)
        m[int(k)] = v
    return m


def read_key(rid):
    """16-byte key of a read id (UUID), to keep the set of seen reads small; other ids as is."""
    try:
        return uuid.UUID(rid).bytes
    except ValueError:
        return rid


def iter_predictions(tsv_files):
    """(read_id, label, confidence) of the collected WarpDemuX tables, streamed."""
    for f in tsv_files:
        with open(f, newline='') as fi:
            for row in csv.DictReader(fi, delimiter='\t'):
                conf = row.get('confidence_score')
                yield (row['read_id'], int(float(row['predicted_barcode'])),
                       float(conf) if conf not in (None, '') else 0.0)


def iter_failed_reads(demux_dirs):
    """Read ids WarpDemuX could not classify (adapter detection failed), from the
    warpdemux_*/failed_reads/*.csv.gz of each demux folder (the `read_id` column, else the first)."""
    for d in demux_dirs:
        for f in sorted(glob.glob(os.path.join(d, 'warpdemux_*', 'failed_reads', '*.csv.gz'))):
            with gzip.open(f, 'rt', newline='') as fi:
                r = csv.reader(fi)
                h = next(r, None)
                if h is None:
                    continue
                h[0] = h[0].lstrip('#')
                col = h.index('read_id') if 'read_id' in h else 0
                for row in r:
                    if row:
                        yield row[col]


def cmd_plan(a):
    """Read lists per sample, streamed from the prediction tables. The pod5 files are not
    read: downstream only the read ids of each <sample>.map.tsv are used (SplitBam)."""
    bc_map = parse_barcode_map(a.barcode_map)
    samples = list(bc_map.values())
    if a.unclassified_name:
        samples.append(a.unclassified_name)

    os.makedirs(a.out_dir, exist_ok=True)
    maps = {s: os.path.join(a.out_dir, f'{s}.map.tsv') for s in samples}
    handles = {s: atomic_open(p) for s, p in maps.items()}
    writers = {s: csv.writer(h, delimiter='\t', lineterminator='\n') for s, h in handles.items()}
    for w in writers.values():
        w.writerow(['read_id', 'filename'])
    fnames = {s: f'{s}_{a.prefix}' for s in samples}
    n_reads = Counter()
    status = Counter()
    unexpected = Counter()
    seen = set()
    dup = 0

    def emit(rid, s):
        if s:  # '' = unclassified output disabled
            writers[s].writerow([rid, fnames[s]])
            n_reads[s] += 1

    for rid, lab, conf in iter_predictions(a.predictions):
        k = read_key(rid)
        if k in seen:
            dup += 1
            continue
        seen.add(k)
        if lab == NOISE_LABEL:
            status['noise (-1)'] += 1
            s = a.unclassified_name
        elif conf < a.min_confidence:
            status['below_min_confidence'] += 1
            s = a.unclassified_name
        elif lab not in bc_map:
            status[f'barcode_{lab:02d}_not_in_barcode_map'] += 1
            unexpected[lab] += 1
            s = a.unclassified_name
        else:
            status[f'barcode_{lab:02d}'] += 1
            s = bc_map[lab]
        emit(rid, s)
    if dup:
        print(f'[plan] WARNING: {dup} duplicated read_ids in prediction tables (first kept)')

    n_failed = 0
    for rid in iter_failed_reads(a.demux_dirs or []):
        k = read_key(rid)
        if k in seen:
            continue
        seen.add(k)
        n_failed += 1
        emit(rid, a.unclassified_name)
    if n_failed:
        status['adapter_detection_failed'] = n_failed

    # Predicted barcodes outside the map: barcodes of the run that no experiment lists (e.g.
    # another project's samples on a shared run). Their reads go to the unclassified table
    # (written, not processed). If *all* labels are unexpected, the barcode names in
    # experiments.yaml or the WarpDemuX model are probably wrong.
    if unexpected:
        where = f"'{a.unclassified_name}'" if a.unclassified_name else 'no table (unclassified output is off)'
        print(f'[plan] WARNING: predicted barcodes not used by any experiment (barcode: reads): '
              f'{dict(sorted(unexpected.items()))}; barcode map {dict(bc_map)}. Their reads go to {where} '
              f'and are not processed further. If these barcodes should be samples, list them under '
              f'samples: in experiments.yaml; if none of the expected barcodes got reads, check the '
              f'barcode names and the run\'s warpdemux_model.')
    mapped = sum(v for k, v in status.items() if k.startswith('barcode_') and k[8:].isdigit())
    if status and not mapped:
        print('[plan] WARNING: none of the reads was predicted as a barcode of the map')

    newest_input = max(os.path.getmtime(f) for f in a.predictions)
    kept = []
    for s, h in handles.items():
        h.close()
        if not finish_if_changed(maps[s], newest_input):
            kept.append(s)
    if kept:
        print(f'[plan] unchanged, left as they were (mtime kept): {", ".join(f"{s}.map.tsv" for s in kept)}')

    counts_path = os.path.join(a.out_dir, 'read_status_counts.tsv')
    with atomic_open(counts_path) as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n')
        w.writerow(['status', 'sample', 'n_reads', 'fraction'])
        total = sum(status.values()) or 1
        inv = {f'barcode_{k:02d}': v for k, v in bc_map.items()}
        for k, v in sorted(status.items()):
            w.writerow([k, inv.get(k, a.unclassified_name or 'discarded'), v, f'{v / total:.4f}'])
    finish(counts_path)

    # summary is written last: it is the gwf completion marker of this step
    summary_path = os.path.join(a.out_dir, 'plan_summary.tsv')
    with atomic_open(summary_path) as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'map', 'n_reads'])
        for s in samples:
            w.writerow([s, os.path.basename(maps[s]), n_reads[s]])
    finish(summary_path)
    print(f'[plan] {len(seen)} reads in {len(samples)} read lists')
    for k, v in sorted(status.items()):
        print(f'[plan]   {k}: {v}')


# --------------------------------------------------------------------------
# verify
# --------------------------------------------------------------------------
def cmd_verify(a):
    import pod5

    expected = Counter()
    with open(a.map, newline='') as fi:
        for row in csv.DictReader(fi, delimiter='\t'):
            expected[row['filename'] + '.pod5'] += 1

    rows, errors = [], []
    for fn, n_exp in sorted(expected.items()):
        path = os.path.join(a.out_dir, fn)
        if not os.path.isfile(path):
            errors.append(f'missing output {path}')
            continue
        size = os.path.getsize(path)
        with pod5.Reader(path) as rd:
            n_obs = rd.num_reads
        if n_obs != n_exp:
            errors.append(f'{fn}: {n_obs} reads written, {n_exp} planned')
        if size > a.max_bytes:
            errors.append(f'{fn}: {size:,} bytes > limit {a.max_bytes:,.0f}')
        rows.append([fn, path, n_obs, size])

    if errors:
        sys.exit('ERROR:\n  ' + '\n  '.join(errors))

    with atomic_open(a.manifest) as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n')
        w.writerow(['filename', 'path', 'n_reads', 'bytes'])
        w.writerows(rows)
    finish(a.manifest)
    print(f'[verify] {len(rows)} files OK, {sum(r[2] for r in rows)} reads -> {a.manifest}')


# --------------------------------------------------------------------------
# split-size
# --------------------------------------------------------------------------
def plan_balanced(reads, n_parts):
    """reads: [(read_id, est_bytes)] -> (part index per read, est bytes per part).

    Greedy balanced partition into exactly n_parts: reads are taken largest
    first and each goes into the part with the fewest bytes so far (ties: the
    lowest part number). Every part gets at least one read when
    len(reads) >= n_parts."""
    import heapq
    if n_parts < 1:
        raise ValueError('n_parts must be >= 1')
    if len(reads) < n_parts:
        raise ValueError(f'{len(reads)} reads cannot fill {n_parts} parts')
    heap = [(0, k) for k in range(n_parts)]
    totals = [0] * n_parts
    assign = [None] * len(reads)
    for i in sorted(range(len(reads)), key=lambda i: (-reads[i][1], i)):
        b, k = heapq.heappop(heap)
        assign[i] = k
        totals[k] = b + reads[i][1]
        heapq.heappush(heap, (totals[k], k))
    return assign, totals


def write_size_plan(reads, assign, prefix, map_path):
    """read_id -> <prefix>_partNNN table (1-based NNN), in pod5 read order."""
    with atomic_open(map_path) as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n')
        w.writerow(['read_id', 'filename'])
        for (rid, _), k in zip(reads, assign):
            w.writerow([rid, f'{prefix}_part{k + 1:03d}'])
    finish(map_path)


def check_reads_once(map_path, out_dir):
    """Every planned read is in its planned part exactly once, and no part
    holds a read that was not planned for it. Returns a list of errors."""
    import pod5
    planned = {}
    with open(map_path, newline='') as fi:
        for row in csv.DictReader(fi, delimiter='\t'):
            planned.setdefault(row['filename'] + '.pod5', set()).add(row['read_id'])
    errors = []
    seen = Counter()
    for fn, ids in sorted(planned.items()):
        path = os.path.join(out_dir, fn)
        if not os.path.isfile(path):
            errors.append(f'missing output {path}')
            continue
        with pod5.Reader(path) as rd:
            got = [str(r.read_id) for r in rd.reads()]
        seen.update(got)
        extra = set(got) - ids
        lost = ids - set(got)
        if extra:
            errors.append(f'{fn}: {len(extra)} reads that were not planned for this part')
        if lost:
            errors.append(f'{fn}: {len(lost)} planned reads missing')
    dups = [r for r, n in seen.items() if n > 1]
    if dups:
        errors.append(f'{len(dups)} reads written more than once, e.g. {dups[0]}')
    return errors


def cmd_split_size(a):
    import shutil
    import subprocess
    import pod5

    limit = a.max_bytes * a.safety_fraction
    reads, seen, n_dup = [], set(), 0
    with pod5.Reader(a.pod5) as rd:
        for rec in rd.reads():
            rid = str(rec.read_id)
            if rid in seen:
                n_dup += 1
                continue
            seen.add(rid)
            reads.append((rid, rec.byte_count + a.per_read_overhead))
    if n_dup:
        print(f'[split-size] WARNING: {n_dup} duplicated read_ids in {a.pod5} (first kept)')
    if len(reads) < a.n_parts:
        sys.exit(f'ERROR: {a.pod5} has {len(reads)} reads, fewer than the {a.n_parts} parts requested')
    assign, totals = plan_balanced(reads, a.n_parts)
    print(f'[split-size] {a.pod5}: {len(reads)} reads, {os.path.getsize(a.pod5):,} bytes -> '
          f'{a.n_parts} parts of {min(totals):,}-{max(totals):,} estimated bytes '
          f'(target <= {limit:,.0f})')
    if max(totals) > limit:
        print('[split-size] WARNING: a part is estimated above max_bytes * safety_fraction; '
              'the size check after writing decides')

    os.makedirs(a.out_dir, exist_ok=True)
    map_path = os.path.join(a.out_dir, f'{a.prefix}.map.tsv')
    write_size_plan(reads, assign, a.prefix, map_path)

    tmp_dir = os.path.join(a.out_dir, f'.{a.prefix}.split_tmp')
    shutil.rmtree(tmp_dir, ignore_errors=True)
    os.makedirs(tmp_dir)
    cmd = [a.pod5_bin, 'subset', a.pod5, '--table', map_path, '--columns', 'filename',
           '--template', '{filename}.pod5', '--output', tmp_dir, '--threads', str(a.threads),
           '--force-overwrite']
    print('[split-size] ' + ' '.join(cmd))
    subprocess.run(cmd, check=True)

    errors = check_reads_once(map_path, tmp_dir)
    for fn in sorted(os.listdir(tmp_dir)):
        size = os.path.getsize(os.path.join(tmp_dir, fn))
        if size > a.max_bytes:
            errors.append(f'{fn}: {size:,} bytes > limit {a.max_bytes:,.0f}')
    if errors:
        sys.exit('ERROR:\n  ' + '\n  '.join(errors))

    for k in range(1, a.n_parts + 1):
        fn = f'{a.prefix}_part{k:03d}.pod5'
        os.replace(os.path.join(tmp_dir, fn), os.path.join(a.out_dir, fn))
    shutil.rmtree(tmp_dir, ignore_errors=True)
    # the existing verify step: read counts per part, size <= limit, manifest (written last)
    cmd_verify(argparse.Namespace(map=map_path, out_dir=a.out_dir, max_bytes=a.max_bytes,
                                  manifest=a.manifest))


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)

    c = sub.add_parser('collect')
    c.add_argument('--demux-dir', required=True, help='the -o folder given to warpdemux demux')
    c.add_argument('--out', required=True)
    c.set_defaults(func=cmd_collect)

    p = sub.add_parser('plan')
    p.add_argument('--predictions', nargs='+', required=True)
    p.add_argument('--demux-dirs', nargs='*', default=[],
                   help='the -o folders given to warpdemux demux (their failed_reads go to unclassified)')
    p.add_argument('--barcode-map', nargs='+', required=True, help='e.g. 3=Sample_A 4=Sample_B')
    p.add_argument('--out-dir', required=True)
    p.add_argument('--prefix', required=True, help='tag used in output names, e.g. run name')
    p.add_argument('--min-confidence', type=float, default=0.0)
    p.add_argument('--unclassified-name', default='unclassified',
                   help="sample name for unassigned reads; '' disables writing them")
    p.set_defaults(func=cmd_plan)

    z = sub.add_parser('split-size', help='split one large pod5 file into exactly N parts')
    z.add_argument('--pod5', required=True, help='the pod5 file to split')
    z.add_argument('--n-parts', type=int, required=True)
    z.add_argument('--prefix', required=True, help='parts are <prefix>_partNNN.pod5 (NNN from 001)')
    z.add_argument('--out-dir', required=True)
    z.add_argument('--max-bytes', type=float, default=10e9, help='every part must be <= this')
    z.add_argument('--safety-fraction', type=float, default=0.95,
                   help='only for the warning on estimated part sizes')
    z.add_argument('--per-read-overhead', type=int, default=1024,
                   help='bytes added per read for read-table metadata (conservative)')
    z.add_argument('--threads', type=int, default=4)
    z.add_argument('--pod5-bin', default='pod5', help='pod5 command line tool')
    z.add_argument('--manifest', required=True)
    z.set_defaults(func=cmd_split_size)

    a = ap.parse_args()
    a.func(a)


if __name__ == '__main__':
    main()
