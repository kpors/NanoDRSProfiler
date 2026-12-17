#!/usr/bin/env python3
"""Cut the small, anonymised test pod5 file out of a real run (run once, by the maintainers).

    conda activate isomod_pod5
    python test/make_test_data.py --pod5 /path/to/run/*.pod5 \
        --ids ivt_mut=/path/to/split/plan/bc04.map.tsv --ids ivt_wt=/path/to/split/plan/bc03.map.tsv \
        [--only /path/to/reads_on_construct.txt] --n 250 --out test/data/pod5/test_ivt.pod5

--ids NAME=FILE   read ids of one sample: a text file with one id per line, or a TSV with a read_id
                  column (e.g. WarpDemuX's split/plan/<barcode>.map.tsv); repeat per sample
--only FILE       optional: keep only these read ids (e.g. `samtools view -F 2308 <round-1 BAM> | cut -f1`,
                  the reads that align to the construct)
--n               reads per sample (random, --seed), chosen among the ids that are in the pod5 files;
                  a sample with fewer reads there gets all of them

The run information of every read is anonymised: flow cell, sample, protocol, acquisition and
device ids, host name, operator, experiment name and all start times are replaced by fixed values;
only what describes the chemistry and the signal (sample rate, kit, flow cell product code, pore
type, calibration) is kept. Read ids and signals are kept as they are. The list of read ids per
sample is written next to the pod5 file (<out>.reads.tsv), and the script reads the written file back
and checks that no original identifier is left in it.
"""
import argparse
import csv
import dataclasses
import datetime
import random
import sys

import pod5

FIXED_TIME = datetime.datetime(2026, 1, 1, tzinfo=datetime.timezone.utc)
KEEP_TAGS = {"sample_frequency", "sequencing_kit", "experiment_type", "package", "package_version",
             "selected_speed_bases_per_second", "basecall_config_filename", "flow_cell_product_code",
             "flowcell_type", "device_type", "exp_script_purpose", "asic_version", "configuration_version",
             "distribution_version", "version", "protocols_version"}


def read_ids(path):
    with open(path) as fh:
        first = fh.readline().rstrip("\n").split("\t")
        if "read_id" in first:
            col = first.index("read_id")
            return [row[col] for row in csv.reader(fh, delimiter="\t") if len(row) > col]
        return [first[0]] + [line.split()[0] for line in fh if line.strip()]


def anonymise(info):
    tags = {k: v for k, v in info.context_tags.items() if k in KEEP_TAGS}
    tracking = {k: v for k, v in info.tracking_id.items() if k in KEEP_TAGS}
    return dataclasses.replace(
        info,
        acquisition_id="00000000000000000000000000000000anonymous",
        acquisition_start_time=FIXED_TIME,
        experiment_name="test",
        flow_cell_id="FLOWCELL",
        protocol_name=info.protocol_name.split(":")[-1] if info.protocol_name else "",
        protocol_run_id="00000000-0000-0000-0000-000000000000",
        protocol_start_time=FIXED_TIME,
        sample_id="test",
        sequencer_position="X1",
        system_name="host",
        system_type=info.system_type,
        context_tags=tags,
        tracking_id=tracking,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pod5", nargs="+", required=True)
    ap.add_argument("--ids", action="append", required=True, metavar="NAME=FILE")
    ap.add_argument("--only")
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    only = set(read_ids(a.only)) if a.only else None
    present = set()
    for path in a.pod5:
        with pod5.Reader(path) as reader:
            present.update(str(i) for i in reader.read_ids)
    rng = random.Random(a.seed)
    wanted = {}
    for item in a.ids:
        name, path = item.split("=", 1)
        ids = [i for i in dict.fromkeys(read_ids(path)) if i in present and (only is None or i in only)]
        if not ids:
            sys.exit(f"{name}: none of its reads are in the pod5 files")
        if len(ids) < a.n:
            print(f"{name}: only {len(ids)} of its reads are in the pod5 files, taking all of them", file=sys.stderr)
        for i in rng.sample(ids, min(a.n, len(ids))):
            wanted[i] = name

    secrets, written = set(), 0
    with pod5.Writer(a.out) as writer:
        for path in a.pod5:
            with pod5.Reader(path) as reader:
                for rec in reader.reads(selection=[i for i in wanted], missing_ok=True):
                    read = rec.to_read()
                    info = read.run_info
                    secrets |= {info.flow_cell_id, info.sample_id, info.protocol_run_id, info.acquisition_id,
                                info.system_name, info.experiment_name}
                    read.run_info = anonymise(info)
                    writer.add_read(read)
                    written += 1
    if written != len(wanted):
        sys.exit(f"wrote {written} reads, {len(wanted)} were chosen (ids missing from the pod5 files?)")
    with open(a.out + ".reads.tsv", "w") as fh:
        fh.write("read_id\tsample\n")
        for i, name in sorted(wanted.items(), key=lambda x: (x[1], x[0])):
            fh.write(f"{i}\t{name}\n")

    secrets = {s for s in secrets if s and len(s) > 3}
    with pod5.Reader(a.out) as reader:
        for rec in reader.reads():
            info = rec.run_info
            text = repr(dataclasses.asdict(info)) if dataclasses.is_dataclass(info) else repr(info)
            left = [s for s in secrets if s in text]
            if left:
                sys.exit(f"identifier(s) left in the run information: {left}")
    print(f"wrote {a.out}: {written} reads ({', '.join(f'{n}: {list(wanted.values()).count(n)}' for n in dict.fromkeys(wanted.values()))}); "
          f"run information anonymised")


if __name__ == "__main__":
    main()
