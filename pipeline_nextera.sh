#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
source ./config.conf

fail() {
    printf 'Ошибка: %s\n' "$*" >&2
    exit 1
}

(( $# <= 1 )) || fail 'запуск: bash pipeline_nextera.sh [nextera|hisat3n]'
case "${1-nextera}" in
    nextera)
        experiment="$PWD/experiments/nextera_L001"
        aligner=hisat2
        ;;
    hisat3n)
        experiment="$PWD/experiments/hisat3n_ct"
        aligner=hisat3n
        ;;
    *)
        fail 'режим должен быть nextera или hisat3n'
        ;;
esac

benchmark_env="$PWD/.hg001-envs/benchmark"
truth_vcf="$PWD/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
benchmark_bed="$PWD/benchmark/main/HG001.panel_giab.GRCh38.bed"
if [[ $REF_FASTA != /* ]]; then
    REF_FASTA="$PWD/$REF_FASTA"
fi

bam_prefix="$experiment/$SAMPLE.WGS_WES.$aligner"
markdup_bam="$bam_prefix.markdup.bam"
recal_table="$experiment/$SAMPLE.WGS_WES.recal.table"
bqsr_bam="$bam_prefix.bqsr.bam"
clair3_log="$experiment/clair3.log"
raw_vcf="$experiment/clair3/merge_output.vcf.gz"
pass_vcf="$experiment/$SAMPLE.pass.vcf.gz"
benchmark_prefix="$experiment/benchmark/$SAMPLE.panel_giab"
summary="$benchmark_prefix.summary.csv"
work_dir="$experiment/.pipeline.work"

RUN_CORE=(conda run --no-capture-output --prefix "$CORE_ENV")
RUN_CLAIR3=(conda run --no-capture-output --prefix "$CLAIR3_ENV")
RUN_BENCHMARK=(conda run --no-capture-output --prefix "$benchmark_env")
io_threads=$((THREADS - 1))

require_files() {
    local file
    for file; do
        [[ -s $file ]] || fail "файл отсутствует или пуст: $file"
    done
}

file_ready() {
    local file=$1 input
    shift
    [[ -s $file ]] || return 1
    for input; do
        [[ -e $input && ! $input -nt $file ]] || return 1
    done
}

ensure_vcf_index() {
    local vcf=$1
    if ! file_ready "$vcf.tbi" "$vcf"; then
        "${RUN_CORE[@]}" bcftools index --tbi --force --output "$work_dir/rebuilt.tbi" "$vcf"
        require_files "$work_dir/rebuilt.tbi"
        mv -f -- "$work_dir/rebuilt.tbi" "$vcf.tbi"
    fi
}

publish_vcf() {
    local staged=$1 target=$2
    require_files "$staged"
    ensure_vcf_index "$staged"
    rm -f -- "$target.tbi" "$target.csi"
    mv -f -- "$staged" "$target"
    mv -f -- "$staged.tbi" "$target.tbi"
}

clair3_complete() {
    grep -Fq '7/7 Merge pileup VCF and full-alignment VCF' "$clair3_log" &&
        grep -Fq 'Finish calling, output file:' "$clair3_log" &&
        ! grep -Eq '(^\[ERROR\]|Traceback \(most recent call last\)|No merged VCF produced)' "$clair3_log" &&
        "${RUN_CORE[@]}" bcftools view -h "$1" > /dev/null
}

benchmark_complete() {
    grep -q '^SNP,PASS,' "$1" && grep -q '^INDEL,PASS,' "$1"
}

printf '=== Проверки входов: %s ===\n' "$experiment"
command -v conda > /dev/null || fail 'conda не найдена в PATH'
command -v flock > /dev/null || fail 'flock не найдена в PATH'
require_files "$markdup_bam" "$recal_table" "$REF_FASTA" "$REF_FASTA.fai" \
    "$CORE_ENV/conda-meta/history" "$CLAIR3_ENV/conda-meta/history" "$benchmark_env/conda-meta/history" \
    "$CLAIR3_MODEL/pileup.pt" "$CLAIR3_MODEL/full_alignment.pt" "$truth_vcf" "$truth_vcf.tbi" "$benchmark_bed"

exec {lock_fd}>>"$experiment/.pipeline.lock"
flock -n "$lock_fd" || fail 'экспериментальный пайплайн уже запущен в этой папке'
rm -rf -- "$work_dir"
trap 'rm -rf -- "$work_dir"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
mkdir -p -- "$work_dir/tmp" "$experiment/clair3" "$experiment/benchmark"
export TMPDIR="$work_dir/tmp"

echo '=== Шаг 1: ApplyBQSR ==='
if file_ready "$bqsr_bam" "$markdup_bam" "$recal_table" "$REF_FASTA" &&
    "${RUN_CORE[@]}" samtools quickcheck "$bqsr_bam"; then
    printf 'Пропуск ApplyBQSR — готов %s\n' "$bqsr_bam"
else
    staged_bam="$work_dir/recalibrated.bam"
    "${RUN_CORE[@]}" gatk --java-options "$JAVA_MEM -XX:ActiveProcessorCount=2" ApplyBQSR \
        --tmp-dir "$TMPDIR" -R "$REF_FASTA" -I "$markdup_bam" --bqsr-recal-file "$recal_table" \
        -O "$staged_bam" --create-output-bam-index true > "$experiment/applybqsr.log" 2>&1 ||
        fail "сбой ApplyBQSR. См. $experiment/applybqsr.log"
    "${RUN_CORE[@]}" samtools quickcheck -v "$staged_bam"
    rm -f -- "$bqsr_bam.bai" "${bqsr_bam%.bam}.bai"
    mv -f -- "$staged_bam" "$bqsr_bam"
    for staged_index in "$staged_bam.bai" "${staged_bam%.bam}.bai"; do
        if [[ -s $staged_index ]]; then
            mv -f -- "$staged_index" "$bqsr_bam.bai"
            break
        fi
    done
fi
bam_index="$bqsr_bam.bai"
[[ -e $bam_index ]] || bam_index="${bqsr_bam%.bam}.bai"
if ! file_ready "$bam_index" "$bqsr_bam"; then
    "${RUN_CORE[@]}" samtools index -@ "$io_threads" "$bqsr_bam" "$work_dir/rebuilt.bai"
    require_files "$work_dir/rebuilt.bai"
    mv -f -- "$work_dir/rebuilt.bai" "$bqsr_bam.bai"
fi

echo '=== Шаг 2: Clair3 ==='
call_inputs=("$bqsr_bam" "$REF_FASTA" "$CLAIR3_MODEL/pileup.pt" "$CLAIR3_MODEL/full_alignment.pt")
call_settings="$SAMPLE|$REF_FASTA|$CLAIR3_MODEL|$CLAIR3_CONTIGS"
settings_file="$experiment/clair3/.settings"
if [[ -s $settings_file && $(<"$settings_file") == "$call_settings" ]] &&
    file_ready "$raw_vcf" "${call_inputs[@]}" && clair3_complete "$raw_vcf"; then
    printf 'Пропуск Clair3 — готов %s\n' "$raw_vcf"
else
    rm -f -- "$settings_file"
    "${RUN_CLAIR3[@]}" run_clair3.sh --bam_fn="$bqsr_bam" --ref_fn="$REF_FASTA" --threads="$THREADS" \
        --platform=ilmn --model_path="$CLAIR3_MODEL" --ctg_name="$CLAIR3_CONTIGS" --sample_name="$SAMPLE" \
        --output="$work_dir/clair3" --remove_intermediate_dir > "$clair3_log" 2>&1 ||
        fail "сбой Clair3. См. $clair3_log"
    staged_vcf="$work_dir/clair3/merge_output.vcf.gz"
    require_files "$staged_vcf"
    clair3_complete "$staged_vcf" || fail "Clair3 не подтвердил полное слияние. См. $clair3_log"
    publish_vcf "$staged_vcf" "$raw_vcf"
    printf '%s\n' "$call_settings" > "$settings_file"
fi
ensure_vcf_index "$raw_vcf"

echo '=== Шаг 3: PASS VCF ==='
if file_ready "$pass_vcf" "$raw_vcf" && "${RUN_CORE[@]}" bcftools view -h "$pass_vcf" > /dev/null; then
    printf 'Пропуск фильтрации — готов %s\n' "$pass_vcf"
else
    staged_pass="$work_dir/$SAMPLE.pass.vcf.gz"
    "${RUN_CORE[@]}" bcftools view --threads "$io_threads" --apply-filters PASS --output-type z \
        --output "$staged_pass" "$raw_vcf"
    publish_vcf "$staged_pass" "$pass_vcf"
fi
ensure_vcf_index "$pass_vcf"

echo '=== Шаг 4: Сравнение с GIAB v4.2.1 ==='
if file_ready "$summary" "$pass_vcf" "$truth_vcf" "$benchmark_bed" "$REF_FASTA" && benchmark_complete "$summary"; then
    printf 'Пропуск hap.py — готов %s\n' "$summary"
else
    staged_prefix="$work_dir/${benchmark_prefix##*/}"
    staged_summary="$staged_prefix.summary.csv"
    "${RUN_BENCHMARK[@]}" env HGREF="$REF_FASTA" TMPDIR="$TMPDIR" hap.py "$truth_vcf" "$pass_vcf" \
        -f "$benchmark_bed" -r "$REF_FASTA" --engine vcfeval --threads "$THREADS" \
        --scratch-prefix "$TMPDIR" -o "$staged_prefix" > "$benchmark_prefix.run.log" 2>&1 ||
        fail "сбой hap.py. См. $benchmark_prefix.run.log"
    require_files "$staged_summary"
    benchmark_complete "$staged_summary" || fail "hap.py не записал сводку SNP и INDEL. См. $benchmark_prefix.run.log"
    for result in "$staged_prefix".*; do
        if [[ -f $result && $result != "$staged_summary" ]]; then
            mv -f -- "$result" "$experiment/benchmark/"
        fi
    done
    mv -f -- "$staged_summary" "$summary"
fi

printf 'Сводка GIAB — %s\n' "$summary"
cat -- "$summary"
