#!/usr/bin/env bash
# Check the outputs of the test run: bash test/check_outputs.sh [test/run]
set -uo pipefail
RUN=${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/run}
R="$RUN/results/ivt_test"
fail=0
ok() { echo "ok    $1"; }
bad() { echo "FAIL  $1"; fail=1; }

for f in figures/ivt_test_200nt_V617F_polya_transcript_modifications_coverage.pdf \
         figures/ivt_mut_vs_ivt_wt_modification_signatures.pdf \
         figures/ivt_test_per_read_current.pdf \
         figures/200nt_V617F_polya_isoforms_polya_len.pdf \
         figures/200nt_V617F_polya_sashimi.pdf \
         quantity/200nt_V617F_polya_splice_patterns.tsv \
         quantity/ivt_test_nanocount_est_count.tsv \
         quantity/ivt_test_nanocount_tpm.tsv \
         quantity/ivt_test_ivt_wt_nanocount.tsv \
         quantity/ivt_test_ivt_mut_nanocount.tsv; do
    if [ -s "$R/$f" ]; then ok "$f"; else bad "$f missing or empty"; fi
done
for f in VERSION software_versions.tsv config/pipeline.yaml config/experiments.yaml; do
    if [ -s "$RUN/pipeline_info/$f" ]; then ok "pipeline_info/$f"; else bad "pipeline_info/$f missing"; fi
done

# both barcodes were demultiplexed and counted
counts="$R/quantity/ivt_test_nanocount_est_count.tsv"
if [ -s "$counts" ]; then
    awk -F'\t' 'NR == 1 {for (i = 2; i <= NF; i++) name[i] = $i; next}
                $1 == "200nt_V617F_polya" {for (i = 2; i <= NF; i++) if ($i + 0 < 20) low = low " " name[i]}
                END {if (low) {print "FAIL  fewer than 20 reads counted in:" low; exit 1}
                     print "ok    both samples have reads on the construct"}' "$counts" || fail=1
fi

# round 2: every read has modification calls (threshold 0)
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$(python -c "import yaml; print(yaml.safe_load(open('$RUN/config/pipeline.yaml'))['conda_envs']['dorado'])")"
for s in ivt_wt ivt_mut; do
    bam="$RUN/temp/ivt_test/bam_round2/ivt_test_${s}_merged_filtered.bam"
    n=$(samtools view -c "$bam" 2>/dev/null || echo 0)
    n_ml=$(samtools view "$bam" 2>/dev/null | grep -c $'\tML:B:C,' || true)
    if [ "$n" -gt 0 ] && [ "$n" -eq "$n_ml" ]; then ok "round 2 $s: all $n reads have modification calls"
    else bad "round 2 $s: $n_ml of $n reads have modification calls"; fi
done

if [ "$fail" -eq 0 ]; then echo "All checks passed."; else echo "Some checks failed."; exit 1; fi
