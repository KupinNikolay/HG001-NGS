#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
source ./config.conf

usage() {
    printf 'Использование: bash pipeline.sh pilot|full\n'
    printf '             bash pipeline.sh cleanup pilot|full\n'
}

fail() {
    printf 'Ошибка: %s\n' "$*" >&2
    exit 1
}

cleanup=false
if [[ ${1:-} == cleanup ]]; then
    cleanup=true
    shift
fi
if [[ $# != 1 || ( $1 != pilot && $1 != full ) ]]; then
    usage >&2
    exit 2
fi
mode=$1

if [[ $mode == pilot ]]; then
    scope=pipeline_pilot
    expected_parts=1
    expected_groups=1
    contigs=chr20
else
    scope=main
    expected_parts=23
    expected_groups=5
    contigs=$CLAIR3_CONTIGS
fi

trim_dir="$DIR_TRIMMED/$scope"
qc_dir="$DIR_QC/$scope"
multiqc_dir="$qc_dir/multiqc"
aligned_dir="$DIR_ALIGNED/$scope"
qualimap_dir="$DIR_QUALIMAP/$scope"
coverage_dir="$DIR_COVERAGE/$scope"
dedup_dir="$DIR_DEDUP/$scope"
variants_dir="$DIR_VARIANTS/$scope"
clair3_dir="$variants_dir/clair3"
work_dir="$PWD/.hg001-$scope.work"

merged_bam="$aligned_dir/$SAMPLE.hisat2.sorted.bam"
markdup_bam="$dedup_dir/$SAMPLE.hisat2.markdup.bam"
recal_bam="$dedup_dir/$SAMPLE.hisat2.bqsr.bam"
dup_metrics="$dedup_dir/$SAMPLE.markduplicates.metrics.txt"
recal_table="$dedup_dir/$SAMPLE.recal.table"
flagstat="$qc_dir/hisat2/$SAMPLE.flagstat.txt"
clair3_log="$qc_dir/$SAMPLE.clair3.log"
raw_vcf="$clair3_dir/merge_output.vcf.gz"
pass_vcf="$variants_dir/$SAMPLE.pass.vcf.gz"
all_stats="$qc_dir/variants/$SAMPLE.all.bcftools.stats.txt"
pass_stats="$qc_dir/variants/$SAMPLE.pass.bcftools.stats.txt"
coverage_prefix="$coverage_dir/$SAMPLE.panel"
panel_mean="$coverage_prefix.mean.tsv"

RUN_CORE=(conda run --no-capture-output --prefix "$CORE_ENV")
RUN_CLAIR3=(conda run --no-capture-output --prefix "$CLAIR3_ENV")

declare -a parts=() groups=()
declare -A input_r1=() input_r2=() part_group=()
declare -A group_library=() group_unit=() group_max_insert=()

# Проверки входов и результатов
require_file() {
    [[ -s $1 ]] || fail "файл отсутствует или пуст: $1"
}

file_ready() {
    local file=$1 input
    shift
    [[ -s $file ]] || return 1
    for input; do
        [[ -e $input && ! $input -nt $file ]] || return 1
    done
}

# При первом запуске принимаем результаты прежней версии по самим файлам и отчётам.
settings_match() {
    [[ ! -e $1 || $(<"$1") == "$2" ]]
}

save_settings() {
    local record=$1 values=$2
    if [[ ! -f $record || $(<"$record") != "$values" ]]; then
        printf '%s\n' "$values" > "$work_dir/${record##*/}.new"
        mv -f -- "$work_dir/${record##*/}.new" "$record"
    fi
}

read_manifest() {
    local manifest=$1 max_insert=$2
    local header sample run flowcell library lane part barcode r1 url1 md51 size1 r2 rest
    local key group
    require_file "$manifest"

    {
        IFS= read -r header
        [[ ${header%%$'\t'*} == sample ]] || fail "ожидается TSV-манифест с заголовком: $manifest"
        while IFS=$'\t' read -r sample run flowcell library lane part barcode r1 url1 md51 size1 r2 rest || [[ -n $sample ]]; do
            [[ -n $sample ]] || continue
            if [[ $mode == pilot && $library/$lane/$part != U0b/L001/001 ]]; then
                continue
            fi
            [[ $sample == "$SAMPLE" ]] || fail "неожиданный образец $sample в $manifest"
            [[ $r1 == *.fastq.gz && $r2 == *.fastq.gz && $r1 != */* && $r2 != */* ]] ||
                fail "нужны имена двух FASTQ в строке $library/$lane/$part ($manifest)"

            key="${library}_${lane}_${part}"
            group="$flowcell.$lane.$library"
            [[ $key =~ ^[[:alnum:]_.-]+$ && $group =~ ^[[:alnum:]_.-]+$ ]] ||
                fail "некорректное имя части или группы в $manifest: $key, $group"
            [[ ! ${part_group[$key]+exists} ]] || fail "часть $key повторяется в манифестах"

            parts+=("$key")
            input_r1[$key]="$DIR_RAW/$r1"
            input_r2[$key]="$DIR_RAW/$r2"
            part_group[$key]=$group
            if [[ ! ${group_library[$group]+exists} ]]; then
                groups+=("$group")
                group_library[$group]=$library
                group_unit[$group]="$flowcell.$lane.$barcode"
                group_max_insert[$group]=$max_insert
            fi
        done
    } < "$manifest"
}

check_inputs() {
    local part vcf
    for part in "${parts[@]}"; do
        require_file "${input_r1[$part]}"
        require_file "${input_r2[$part]}"
    done
    require_file "$REF_FASTA"
    require_file "$QUALIMAP_SCRIPT"
    require_file "$CLAIR3_ENV/conda-meta/history"
    require_file "$CLAIR3_MODEL/pileup.pt"
    require_file "$CLAIR3_MODEL/full_alignment.pt"
    require_file "$CLAIR3_ENV/bin/preprocess/realign/realigner"
    require_file "$CLAIR3_ENV/bin/preprocess/realign/debruijn_graph"
    for vcf in "$KNOWN_SNPS" "$KNOWN_INDELS"; do
        require_file "$vcf"
        require_file "$vcf.tbi"
    done
    if [[ $mode == full ]]; then
        require_file "$TARGET_BED"
    fi
    [[ $THREADS =~ ^[1-9][0-9]*$ && $ALIGN_JOBS =~ ^[1-9][0-9]*$ && $SORT_THREADS =~ ^(0|[1-9][0-9]*)$ ]] ||
        fail 'THREADS, ALIGN_JOBS и SORT_THREADS должны быть целыми числами'
    (( THREADS >= 2 )) || fail 'для HISAT2 и сортировки нужны как минимум два CPU'
}

panel_bases() {
    # Считаем все основания панели, в том числе на хромосомах без выравниваний.
    awk '
        NR == FNR { length_by_contig[$1] = $2; next }
        !NF || /^#/ { next }
        !($1 in length_by_contig) || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ ||
        $2 + 0 < last_end[$1] || $3 + 0 <= $2 + 0 || $3 + 0 > length_by_contig[$1] + 0 {
            print "Некорректный, перекрывающийся или неотсортированный интервал BED: " $0 > "/dev/stderr"
            invalid = 1
            exit 1
        }
        { last_end[$1] = $3 + 0; bases += $3 - $2 }
        END { if (invalid || bases == 0) exit 1; printf "%.0f\n", bases }
    ' "$REF_FASTA.fai" "$TARGET_BED"
}

bam_ready() {
    file_ready "$@" && "${RUN_CORE[@]}" samtools quickcheck "$1" > /dev/null 2>&1
}

bam_index_ready() {
    local bam=$1
    if [[ -e $bam.bai ]]; then
        file_ready "$bam.bai" "$bam"
    else
        file_ready "${bam%.bam}.bai" "$bam"
    fi
}

merged_bam_ready() {
    local actual expected
    bam_ready "$merged_bam" "$@" || return 1
    actual=$("${RUN_CORE[@]}" samtools view -H "$merged_bam" | awk -F '\t' '
        $1 == "@RG" {
            for (i = 2; i <= NF; i++) {
                if ($i ~ /^ID:/) print substr($i, 4)
            }
        }
    ' | LC_ALL=C sort) || return 1
    expected=$(printf '%s\n' "${groups[@]}" | LC_ALL=C sort)
    [[ $actual == "$expected" ]]
}

vcf_ready() {
    file_ready "$@" && "${RUN_CORE[@]}" bcftools view -h "$1" > /dev/null 2>&1
}

clair3_complete() {
    local vcf=$1
    shift
    file_ready "$clair3_log" "$@" &&
    grep -Fq '7/7 Merge pileup VCF and full-alignment VCF' "$clair3_log" &&
    grep -Fq 'Finish calling, output file:' "$clair3_log" &&
    ! grep -Eq '(^\[ERROR\]|Traceback \(most recent call last\)|No merged VCF produced)' "$clair3_log" &&
    vcf_ready "$vcf" "$@"
}

check_outputs() {
    bam_ready "$recal_bam" && bam_index_ready "$recal_bam" ||
        fail "рекалиброванный BAM или его индекс не готовы: $recal_bam"
    clair3_complete "$raw_vcf" && file_ready "$raw_vcf.tbi" "$raw_vcf" ||
        fail "Clair3 не подтвердил создание полного VCF и его индекса. См. $clair3_log"
    vcf_ready "$pass_vcf" "$raw_vcf" && file_ready "$pass_vcf.tbi" "$pass_vcf" ||
        fail "PASS VCF или его индекс не готовы: $pass_vcf"
    require_file "$multiqc_dir/multiqc_report.html"
    if [[ $mode == full ]]; then
        require_file "$panel_mean"
    fi
}

# Служебные команды для индекса HISAT2 и отчётов
has_hisat_index() {
    local prefix=$1 extension=$2 i
    for i in {1..8}; do
        file_ready "$prefix.$i.$extension" "$REF_FASTA" || return 1
    done
}

multiqc_ready() {
    local report=$1 sources
    shift
    file_ready "$multiqc_dir/$report" "$@" && grep -Fiq '</html>' "$multiqc_dir/$report" || return 1
    for sources in "$multiqc_dir/${report%.html}_data"/multiqc_sources.*; do
        [[ -s $sources ]] && return 0
    done
    return 1
}

run_multiqc() {
    local report=$1
    shift
    if multiqc_ready "$report" "$@"; then
        printf 'Пропуск MultiQC — готов %s\n' "$multiqc_dir/$report"
        return
    fi
    # Sickle пишет имена входов и число пар перед строкой, которую ищет MultiQC.
    "${RUN_CORE[@]}" multiqc --force --outdir "$multiqc_dir" --filename "$report" \
        --data-dir --cl-config '{sp: {sickle: {num_lines: 20}}, zip_data_dir: false}' "$@"
    multiqc_ready "$report" || fail "MultiQC не создал полный отчёт: $report"
}

write_output() {
    local target=$1 temporary="$work_dir/${1##*/}"
    shift
    "$@" > "$temporary"
    require_file "$temporary"
    mv -f -- "$temporary" "$target"
}

publish_bam() {
    local source=$1 target=$2
    bam_ready "$source" || fail "BAM повреждён или не завершён: $source"
    rm -f -- "$target.bai" "${target%.bam}.bai"
    mv -f -- "$source" "$target"
    if [[ -s $source.bai ]]; then
        mv -f -- "$source.bai" "$target.bai"
    elif [[ -s ${source%.bam}.bai ]]; then
        mv -f -- "${source%.bam}.bai" "${target%.bam}.bai"
    fi
}

ensure_bam_index() {
    local bam=$1
    if ! bam_index_ready "$bam"; then
        "${RUN_CORE[@]}" samtools index -@ "$io_threads" "$bam" "$work_dir/rebuilt.bai"
        require_file "$work_dir/rebuilt.bai"
        mv -f -- "$work_dir/rebuilt.bai" "$bam.bai"
    fi
}

ensure_vcf_index() {
    local vcf=$1
    if ! file_ready "$vcf.tbi" "$vcf"; then
        "${RUN_CORE[@]}" bcftools index --tbi --force --output "$work_dir/rebuilt.tbi" "$vcf"
        require_file "$work_dir/rebuilt.tbi"
        mv -f -- "$work_dir/rebuilt.tbi" "$vcf.tbi"
    fi
}

# Распределяем независимые задания и дожидаемся всех процессов перед следующим этапом.
run_jobs() {
    local limit=$1 worker=$2 slot index pid failed=0
    shift 2
    local -a items=("$@") pids=()
    for ((slot = 0; slot < limit && slot < ${#items[@]}; slot++)); do
        (
            for ((index = slot; index < ${#items[@]}; index += limit)); do
                "$worker" "${items[index]}"
            done
        ) &
        pids+=("$!")
    done
    for pid in "${pids[@]}"; do
        wait "$pid" || failed=1
    done
    (( failed == 0 )) || fail "ошибка параллельной обработки: $worker"
}

fastp_part() {
    local part=$1 log="$qc_dir/raw/$1.fastp.log"
    "${RUN_CORE[@]}" fastp --thread "$fastp_threads" \
        -i "${input_r1[$part]}" -I "${input_r2[$part]}" \
        --disable_adapter_trimming --disable_quality_filtering --disable_length_filtering --disable_trim_poly_g \
        -h "$work_dir/$part.fastp.html" -j "$work_dir/$part.fastp.json" > "$log" 2>&1 ||
        fail "сбой fastp для $part. См. $log"
    require_file "$work_dir/$part.fastp.html"
    require_file "$work_dir/$part.fastp.json"
    mv -f -- "$work_dir/$part.fastp.html" "$work_dir/$part.fastp.json" "$qc_dir/raw/"
}

run_fastp_reports() {
    (( $# > 0 )) || return 0
    local jobs=$(( THREADS / 4 ))
    local fastp_threads
    # На каждую пару резервируем два потока чтения. Отчётный режим не пишет FASTQ.
    (( jobs > 0 )) || jobs=1
    (( jobs <= $# )) || jobs=$#
    fastp_threads=$(( THREADS / jobs - 2 ))
    (( fastp_threads > 0 )) || fastp_threads=1
    printf 'fastp — до %s пар одновременно, рабочих потоков на пару: %s\n' "$jobs" "$fastp_threads"
    run_jobs "$jobs" fastp_part "$@"
}

fastqc_prefix() {
    local name=${1##*/}
    printf '%s/%s_fastqc\n' "$2" "${name%.fastq.gz}"
}

fastqc_ready() {
    local prefix=$1
    shift
    file_ready "$prefix.html" "$@" && file_ready "$prefix.zip" "$@"
}

run_fastqc() {
    local output=$1 read prefix
    shift
    (( $# > 0 )) || return 0
    local threads=$(( THREADS < $# ? THREADS : $# ))
    "${RUN_CORE[@]}" fastqc -t "$threads" -o "$work_dir" "$@"
    for read; do
        prefix=$(fastqc_prefix "$read" "$work_dir")
        fastqc_ready "$prefix" || fail "FastQC не создал оба отчёта для $read"
        mv -f -- "$prefix.html" "$prefix.zip" "$output/"
    done
}

trim_log_ready() {
    local part=$1 log="$qc_dir/sickle/$1.sickle.log"
    settings_match "$qc_dir/sickle/$part.settings" "$trim_settings" &&
        file_ready "$log" "${input_r1[$part]}" "${input_r2[$part]}" &&
        grep -Fq 'FastQ paired records kept:' "$log"
}

trim_files_ready() {
    local part=$1
    trim_log_ready "$part" &&
        file_ready "$trim_dir/${part}_R1.trim.fastq.gz" "${input_r1[$part]}" "${input_r2[$part]}" &&
        file_ready "$trim_dir/${part}_R2.trim.fastq.gz" "${input_r1[$part]}" "${input_r2[$part]}" &&
        file_ready "$trim_dir/$part.singletons.fastq.gz" "${input_r1[$part]}" "${input_r2[$part]}"
}

trim_part() {
    local part=$1 log="$qc_dir/sickle/$1.sickle.log"
    "${RUN_CORE[@]}" sickle pe -f "${input_r1[$part]}" -r "${input_r2[$part]}" \
        -t sanger -q "$SICKLE_QUALITY" -l "$SICKLE_MIN_LENGTH" -g \
        -o "$work_dir/${part}_R1.trim.fastq.gz" -p "$work_dir/${part}_R2.trim.fastq.gz" \
        -s "$work_dir/$part.singletons.fastq.gz" > "$work_dir/$part.sickle.log" 2>&1 || {
        mv -f -- "$work_dir/$part.sickle.log" "$log"
        fail "сбой Sickle для $part. См. $log"
    }
    require_file "$work_dir/${part}_R1.trim.fastq.gz"
    require_file "$work_dir/${part}_R2.trim.fastq.gz"
    require_file "$work_dir/$part.singletons.fastq.gz"
    mv -f -- "$work_dir/${part}_R1.trim.fastq.gz" "$work_dir/${part}_R2.trim.fastq.gz" \
        "$work_dir/$part.singletons.fastq.gz" "$trim_dir/"
    mv -f -- "$work_dir/$part.sickle.log" "$log"
    save_settings "$qc_dir/sickle/$part.settings" "$trim_settings"
}

align_group() {
    local group=$1 part mates1 mates2 group_bam="$aligned_dir/$SAMPLE.$1.hisat2.sorted.bam"
    local temporary_bam="$work_dir/$SAMPLE.$1.hisat2.sorted.bam"
    local -a reads1=() reads2=()
    for part in "${parts[@]}"; do
        if [[ ${part_group[$part]} == "$group" ]]; then
            reads1+=("$trim_dir/${part}_R1.trim.fastq.gz")
            reads2+=("$trim_dir/${part}_R2.trim.fastq.gz")
        fi
    done
    # HISAT2 принимает списки R1 и R2 в одном порядке, через запятую.
    mates1=$(IFS=,; printf '%s' "${reads1[*]}")
    mates2=$(IFS=,; printf '%s' "${reads2[*]}")
    "${RUN_CORE[@]}" hisat2 --threads "$map_threads" "${shared_index[@]}" --no-spliced-alignment \
        -X "${group_max_insert[$group]}" -x "$HISAT2_INDEX_PREFIX" -1 "$mates1" -2 "$mates2" \
        --rg-id "$group" --rg "SM:$SAMPLE" --rg "LB:${group_library[$group]}" \
        --rg PL:ILLUMINA --rg "PU:${group_unit[$group]}" --new-summary 2> "$qc_dir/hisat2/$group.hisat2.log" \
        | "${RUN_CORE[@]}" samtools sort -@ "$map_sort_threads" -m "$SORT_MEM" \
            -T "$work_dir/$group.sort" -o "$temporary_bam" - ||
        fail "сбой картирования или сортировки для $group. См. $qc_dir/hisat2/$group.hisat2.log"
    bam_ready "$temporary_bam" || fail "BAM выравниваний не готов: $group"
    mv -f -- "$temporary_bam" "$group_bam"
    save_settings "$qc_dir/hisat2/$group.settings" "$map_settings"
}

align_batch() {
    local groups_in_batch=$# cpus_per_group=$(( THREADS / $# ))
    local input_reserve sort_limit map_sort_threads map_threads
    local -a shared_index=()
    # Основной поток сортировки и чтение сжатых FASTQ занимают часть бюджета группы.
    input_reserve=$(( cpus_per_group > 2 ? 1 : 0 ))
    sort_limit=$(( cpus_per_group - input_reserve - 2 ))
    map_sort_threads=$(( SORT_THREADS < sort_limit ? SORT_THREADS : sort_limit ))
    map_threads=$(( cpus_per_group - map_sort_threads - input_reserve - 1 ))
    if (( groups_in_batch > 1 )); then
        shared_index=(--mm)
    fi
    printf 'Одновременных групп: %s. Потоков HISAT2 на группу: %s. Дополнительных потоков сортировки: %s.\n' \
        "$groups_in_batch" "$map_threads" "$map_sort_threads"
    run_jobs "$groups_in_batch" align_group "$@"
}

write_variant_stats() {
    local vcf=$1 stats="$all_stats"
    if [[ $vcf == "$pass_vcf" ]]; then
        stats="$pass_stats"
    fi
    if ! file_ready "$stats" "$vcf"; then
        write_output "$stats" "${RUN_CORE[@]}" bcftools stats "$vcf"
    fi
}

clean_intermediates() {
    local part group
    local -a files=()
    for part in "${parts[@]}"; do
        files+=("$trim_dir/${part}_R1.trim.fastq.gz" "$trim_dir/${part}_R2.trim.fastq.gz"
            "$trim_dir/$part.singletons.fastq.gz")
    done
    for group in "${groups[@]}"; do
        files+=("$aligned_dir/$SAMPLE.$group.hisat2.sorted.bam")
    done
    rm -f -- "${files[@]}"
}

echo '=== Проверки: режим, окружение и манифесты ==='
command -v conda >/dev/null || fail 'conda не найдена в PATH'
require_file "$CORE_ENV/conda-meta/history"
read_manifest "$WGS_MANIFEST" "$WGS_MAX_INSERT"
if [[ $mode == full ]]; then
    read_manifest "$WES_MANIFEST" "$WES_MAX_INSERT"
fi
[[ ${#parts[@]} == "$expected_parts" && ${#groups[@]} == "$expected_groups" ]] ||
    fail "режим $mode: ожидается $expected_parts пар FASTQ и $expected_groups групп прочтений"

mkdir -p -- "$DIR_QC"
exec {lock_fd}>>"$DIR_QC/.pipeline.lock"
command -v flock >/dev/null || fail 'flock не найдена в PATH'
flock -n "$lock_fd" || fail 'другой запуск HG001 уже использует папку проекта'

rm -rf -- "$work_dir"
if [[ $cleanup == true ]]; then
    echo '=== Проверки перед очисткой: общий BAM и его индекс ==='
    merged_bam_ready && bam_index_ready "$merged_bam" || fail "общий BAM или его индекс не готовы: $merged_bam"
    echo '=== Очистка результатов тримминга и BAM отдельных групп ==='
    clean_intermediates
    exit 0
fi
check_inputs
if [[ -n ${SERVER_PROFILE:-} ]]; then
    printf 'Профиль JupyterHub по конфигурации — %s, %s CPU, %s ГБ RAM, %s ч\n' \
        "$SERVER_PROFILE" "$THREADS" "${SERVER_RAM_GB:-?}" "${SERVER_TIME_LIMIT_HOURS:-?}"
fi

mkdir -- "$work_dir"
trap 'rm -rf -- "$work_dir"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
export TMPDIR="$work_dir"

# Шаг 1: референс и индексы
echo '=== Шаг 1: Подготовка каталогов и индексов референса ==='
mkdir -p -- "$trim_dir" "$aligned_dir" "$qualimap_dir" "$coverage_dir" "$dedup_dir" "$variants_dir" \
    "$qc_dir/raw" "$qc_dir/trimmed" "$qc_dir/sickle" "$qc_dir/hisat2" "$qc_dir/variants" "$multiqc_dir" \
    "$(dirname -- "$HISAT2_INDEX_PREFIX")"
if ! file_ready "$REF_FASTA.fai" "$REF_FASTA"; then
    "${RUN_CORE[@]}" samtools faidx "$REF_FASTA"
fi
if ! file_ready "${REF_FASTA%.*}.dict" "$REF_FASTA"; then
    "${RUN_CORE[@]}" gatk CreateSequenceDictionary -R "$REF_FASTA" -O "$work_dir/reference.dict"
    mv -f -- "$work_dir/reference.dict" "${REF_FASTA%.*}.dict"
fi
if [[ $mode == full ]]; then
    target_bases=$(panel_bases) || fail "проверьте отсортированный BED без перекрытий: $TARGET_BED"
fi
# SAMtools и сжатие BCFtools используют дополнительные потоки сверх основного.
io_threads=$(( THREADS - 1 ))

# Шаг 2: QC исходных FASTQ
echo '=== Шаг 2: FastQC, fastp и MultiQC для исходных чтений ==='
raw_fastqs=()
raw_qc_sources=()
raw_qc_pending=()
fastp_pending=()
for part in "${parts[@]}"; do
    raw_pair=("${input_r1[$part]}" "${input_r2[$part]}")
    raw_fastqs+=("${raw_pair[@]}")
    if ! file_ready "$qc_dir/raw/$part.fastp.html" "${raw_pair[@]}" ||
        ! file_ready "$qc_dir/raw/$part.fastp.json" "${raw_pair[@]}"; then
        fastp_pending+=("$part")
    fi
    raw_qc_sources+=("$qc_dir/raw/$part.fastp.json")
    for read in "${raw_pair[@]}"; do
        prefix=$(fastqc_prefix "$read" "$qc_dir/raw")
        if ! fastqc_ready "$prefix" "$read"; then
            raw_qc_pending+=("$read")
        fi
        raw_qc_sources+=("$prefix.zip")
    done
done
printf 'Требуют проверки: fastp — %s пар, FastQC — %s FASTQ\n' "${#fastp_pending[@]}" "${#raw_qc_pending[@]}"
run_fastp_reports "${fastp_pending[@]}"
run_fastqc "$qc_dir/raw" "${raw_qc_pending[@]}"
run_multiqc 01_raw.html "${raw_qc_sources[@]}"

# Общий BAM позволяет продолжить после удаления промежуточных FASTQ и BAM групп.
trim_settings="$SICKLE_QUALITY|$SICKLE_MIN_LENGTH"
map_settings="$trim_settings|$REF_FASTA|$HISAT2_INDEX_PREFIX|$WGS_MAX_INSERT"
map_inputs=("$REF_FASTA" "$WGS_MANIFEST" "${raw_fastqs[@]}")
map_manifests=("$WGS_MANIFEST")
if [[ $mode == full ]]; then
    map_settings+="|$WES_MAX_INSERT"
    map_inputs+=("$WES_MANIFEST")
    map_manifests+=("$WES_MANIFEST")
fi
merged_ready=false
if settings_match "$qc_dir/hisat2/$SAMPLE.merged.settings" "$map_settings" && merged_bam_ready "${map_inputs[@]}"; then
    merged_ready=true
fi
group_bams=()
group_logs=()
groups_to_map=()
declare -A needs_mapping=()
for group in "${groups[@]}"; do
    group_bam="$aligned_dir/$SAMPLE.$group.hisat2.sorted.bam"
    group_log="$qc_dir/hisat2/$group.hisat2.log"
    group_bams+=("$group_bam")
    group_logs+=("$group_log")
    group_inputs=("$REF_FASTA" "${map_manifests[@]}")
    for part in "${parts[@]}"; do
        if [[ ${part_group[$part]} == "$group" ]]; then
            group_inputs+=("${input_r1[$part]}" "${input_r2[$part]}")
        fi
    done
    group_record="$qc_dir/hisat2/$group.settings"
    if ! settings_match "$group_record" "$map_settings" ||
        ! file_ready "$group_log" "${group_inputs[@]}" ||
        ! grep -Fiq 'overall alignment rate' "$group_log" ||
        { [[ $merged_ready == false ]] && ! bam_ready "$group_bam" "${group_inputs[@]}"; }; then
        groups_to_map+=("$group")
        needs_mapping[$group]=1
    else
        save_settings "$group_record" "$map_settings"
    fi
done

# Шаг 3: тримминг и повторный QC
echo '=== Шаг 3: Sickle, повторный FastQC и MultiQC ==='
trim_pending=()
for part in "${parts[@]}"; do
    log="$qc_dir/sickle/$part.sickle.log"
    if [[ ${needs_mapping[${part_group[$part]}]+exists} ]] ||
        ! trim_log_ready "$part" ||
        ! fastqc_ready "$qc_dir/trimmed/${part}_R1.trim_fastqc" "$log" ||
        ! fastqc_ready "$qc_dir/trimmed/${part}_R2.trim_fastqc" "$log"; then
        if ! trim_files_ready "$part"; then
            trim_pending+=("$part")
        fi
    fi
done
# Каждая независимая пара занимает один поток Sickle.
run_jobs "$THREADS" trim_part "${trim_pending[@]}"
trimmed_qc_pending=()
trim_qc_sources=()
for part in "${parts[@]}"; do
    log="$qc_dir/sickle/$part.sickle.log"
    trim_log_ready "$part" || fail "нет итоговой статистики Sickle для $part. См. $log"
    save_settings "$qc_dir/sickle/$part.settings" "$trim_settings"
    trim_qc_sources+=("$log")
    for read in "$trim_dir/${part}_R1.trim.fastq.gz" "$trim_dir/${part}_R2.trim.fastq.gz"; do
        prefix=$(fastqc_prefix "$read" "$qc_dir/trimmed")
        if ! fastqc_ready "$prefix" "$log"; then
            require_file "$read"
            trimmed_qc_pending+=("$read")
        fi
        trim_qc_sources+=("$prefix.zip")
    done
done
printf 'Требуют обработки: Sickle — %s пар, FastQC — %s FASTQ\n' "${#trim_pending[@]}" "${#trimmed_qc_pending[@]}"
run_fastqc "$qc_dir/trimmed" "${trimmed_qc_pending[@]}"
run_multiqc 02_trimmed.html "${raw_qc_sources[@]}" "${trim_qc_sources[@]}"

# Шаг 4: картирование по группам прочтений
echo '=== Шаг 4: HISAT2 и сортировка BAM по группам прочтений ==='
if (( ${#groups_to_map[@]} == 0 )); then
    echo 'Пропуск HISAT2 — готов общий BAM или все BAM групп'
else
    if ! has_hisat_index "$HISAT2_INDEX_PREFIX" ht2 && ! has_hisat_index "$HISAT2_INDEX_PREFIX" ht2l; then
        "${RUN_CORE[@]}" hisat2-build --threads "$THREADS" "$REF_FASTA" "$work_dir/hisat2"
        index_extension=ht2
        has_hisat_index "$work_dir/hisat2" "$index_extension" || index_extension=ht2l
        has_hisat_index "$work_dir/hisat2" "$index_extension" || fail 'hisat2-build не создал полный индекс'
        rm -f -- "$HISAT2_INDEX_PREFIX".{1..8}.ht2{,l}
        for i in {1..8}; do
            mv -f -- "$work_dir/hisat2.$i.$index_extension" "$HISAT2_INDEX_PREFIX.$i.$index_extension"
        done
    fi
    map_jobs=$(( ALIGN_JOBS < ${#groups_to_map[@]} ? ALIGN_JOBS : ${#groups_to_map[@]} ))
    while (( map_jobs > 1 && THREADS / map_jobs < SORT_THREADS + 3 )); do
        map_jobs=$(( map_jobs - 1 ))
    done
    printf 'Групп к обработке: %s\n' "${#groups_to_map[@]}"
    # Для последней неполной партии перераспределяем CPU между оставшимися группами.
    for (( offset=0; offset<${#groups_to_map[@]}; offset+=map_jobs )); do
        align_batch "${groups_to_map[@]:offset:map_jobs}"
    done
fi

# Шаг 5: общий BAM и QC выравнивания
echo '=== Шаг 5: Объединение BAM, SAMtools, Qualimap и MultiQC ==='
if [[ $merged_ready == true ]]; then
    printf 'Пропуск объединения — готов %s\n' "$merged_bam"
else
    "${RUN_CORE[@]}" samtools merge -f -@ "$io_threads" -o "$work_dir/${merged_bam##*/}" "${group_bams[@]}"
    publish_bam "$work_dir/${merged_bam##*/}" "$merged_bam"
    merged_bam_ready || fail "общий BAM повреждён или группы прочтений отличаются от манифеста: $merged_bam"
fi
save_settings "$qc_dir/hisat2/$SAMPLE.merged.settings" "$map_settings"
ensure_bam_index "$merged_bam"
if ! file_ready "$flagstat" "$merged_bam"; then
    write_output "$flagstat" "${RUN_CORE[@]}" samtools flagstat -@ "$io_threads" "$merged_bam"
fi
if file_ready "$qualimap_dir/qualimapReport.html" "$merged_bam" &&
    file_ready "$qualimap_dir/genome_results.txt" "$merged_bam"; then
    printf 'Пропуск Qualimap — готов %s/qualimapReport.html\n' "$qualimap_dir"
else
    "${RUN_CORE[@]}" env -u DISPLAY JAVA_OPTS="-Xmx$QUALIMAP_MEM -Djava.awt.headless=true -XX:ActiveProcessorCount=$THREADS" \
        bash "$QUALIMAP_SCRIPT" bamqc -bam "$merged_bam" -nt "$THREADS" \
        --java-mem-size="$QUALIMAP_MEM" -outdir "$work_dir/qualimap"
    require_file "$work_dir/qualimap/qualimapReport.html"
    require_file "$work_dir/qualimap/genome_results.txt"
    cp -a -- "$work_dir/qualimap/." "$qualimap_dir/"
fi
alignment_qc_sources=("${group_logs[@]}" "$flagstat" "$qualimap_dir")
run_multiqc 03_alignment.html "${alignment_qc_sources[@]}"
bam_index_ready "$merged_bam" || fail "для общего BAM не готов индекс: $merged_bam"
echo '=== Автоматическая очистка обрезанных FASTQ и BAM групп ==='
clean_intermediates

# Шаг 6: маркировка дубликатов и рекалибровка
echo '=== Шаг 6: MarkDuplicates, BaseRecalibrator и ApplyBQSR ==='
if bam_ready "$markdup_bam" "$merged_bam" && file_ready "$dup_metrics" "$merged_bam"; then
    printf 'Пропуск MarkDuplicates — готовы %s и метрики\n' "$markdup_bam"
else
    mkdir -- "$work_dir/markduplicates"
    "${RUN_CORE[@]}" gatk --java-options "$MARKDUP_JAVA_MEM -XX:ActiveProcessorCount=$THREADS" MarkDuplicates \
        -I "$merged_bam" -O "$work_dir/${markdup_bam##*/}" -M "$work_dir/${dup_metrics##*/}" \
        --CREATE_INDEX true --TMP_DIR "$work_dir/markduplicates" 2>&1 | tee "$qc_dir/$SAMPLE.markduplicates.log"
    require_file "$work_dir/${dup_metrics##*/}"
    publish_bam "$work_dir/${markdup_bam##*/}" "$markdup_bam"
    mv -f -- "$work_dir/${dup_metrics##*/}" "$dup_metrics"
    rm -rf -- "$work_dir/markduplicates"
fi
ensure_bam_index "$markdup_bam"
recal_settings="$KNOWN_SNPS|$KNOWN_INDELS"
if settings_match "$dedup_dir/$SAMPLE.recal.settings" "$recal_settings" &&
    file_ready "$recal_table" "$markdup_bam" "$REF_FASTA" "$KNOWN_SNPS" "$KNOWN_INDELS" &&
    grep -Fq '#:GATKTable:RecalTable2:' "$recal_table"; then
    printf 'Пропуск BaseRecalibrator — готова %s\n' "$recal_table"
else
    "${RUN_CORE[@]}" gatk --java-options "$JAVA_MEM -XX:ActiveProcessorCount=2" BaseRecalibrator --tmp-dir "$work_dir" \
        -R "$REF_FASTA" -I "$markdup_bam" --known-sites "$KNOWN_SNPS" --known-sites "$KNOWN_INDELS" \
        -O "$work_dir/${recal_table##*/}" 2>&1 | tee "$qc_dir/$SAMPLE.baserecalibrator.log"
    require_file "$work_dir/${recal_table##*/}"
    mv -f -- "$work_dir/${recal_table##*/}" "$recal_table"
fi
save_settings "$dedup_dir/$SAMPLE.recal.settings" "$recal_settings"
if bam_ready "$recal_bam" "$markdup_bam" "$recal_table" "$REF_FASTA"; then
    printf 'Пропуск ApplyBQSR — готов %s\n' "$recal_bam"
else
    "${RUN_CORE[@]}" gatk --java-options "$JAVA_MEM -XX:ActiveProcessorCount=2" ApplyBQSR --tmp-dir "$work_dir" \
        -R "$REF_FASTA" -I "$markdup_bam" --bqsr-recal-file "$recal_table" -O "$work_dir/${recal_bam##*/}" \
        --create-output-bam-index true 2>&1 | tee "$qc_dir/$SAMPLE.applybqsr.log"
    publish_bam "$work_dir/${recal_bam##*/}" "$recal_bam"
fi
ensure_bam_index "$recal_bam"

# Шаг 7: покрытие панели
bam_qc_sources=("$dup_metrics" "$recal_table")
if [[ $mode == full ]]; then
    echo '=== Шаг 7: Покрытие экзомной панели ==='
    coverage_summary="$coverage_prefix.mosdepth.summary.txt"
    if settings_match "$coverage_prefix.settings" "$TARGET_BED" &&
        file_ready "$coverage_summary" "$recal_bam" "$TARGET_BED" &&
        file_ready "$coverage_prefix.regions.bed.gz" "$recal_bam" "$TARGET_BED" &&
        file_ready "$coverage_prefix.mosdepth.region.dist.txt" "$recal_bam" "$TARGET_BED" &&
        file_ready "$coverage_prefix.mosdepth.global.dist.txt" "$recal_bam" "$TARGET_BED"; then
        printf 'Пропуск mosdepth — готов %s\n' "$coverage_summary"
    else
        depth_threads=$(( io_threads < 4 ? io_threads : 4 ))
        temporary_prefix="$work_dir/${coverage_prefix##*/}"
        "${RUN_CORE[@]}" mosdepth --threads "$depth_threads" --no-per-base --by "$TARGET_BED" "$temporary_prefix" "$recal_bam"
        require_file "$temporary_prefix.mosdepth.summary.txt"
        require_file "$temporary_prefix.regions.bed.gz"
        require_file "$temporary_prefix.mosdepth.region.dist.txt"
        require_file "$temporary_prefix.mosdepth.global.dist.txt"
        mv -f -- "$temporary_prefix".* "$coverage_dir/"
    fi
    save_settings "$coverage_prefix.settings" "$TARGET_BED"
    if ! file_ready "$panel_mean" "$coverage_summary"; then
        awk -v sample="$SAMPLE" -v bases="$target_bases" '$1 == "total_region" {
            printf "sample\tpanel_bases\tmean_depth\n%s\t%s\t%.4f\n", sample, bases, $3 / bases
            found = 1
        } END { if (!found) exit 1 }' "$coverage_summary" > "$work_dir/${panel_mean##*/}" ||
            fail "mosdepth не вернул среднюю глубину для панели: $TARGET_BED"
        mv -f -- "$work_dir/${panel_mean##*/}" "$panel_mean"
    fi
    bam_qc_sources+=("$coverage_summary" "$coverage_prefix.mosdepth.region.dist.txt" "$coverage_prefix.mosdepth.global.dist.txt")
fi
run_multiqc 04_bam.html "${bam_qc_sources[@]}"

# Шаг 8: вызов вариантов, фильтрация и статистика
echo '=== Шаг 8: Clair3 и статистика VCF ==='
call_settings="$contigs|$REF_FASTA|$CLAIR3_MODEL"
call_inputs=("$recal_bam" "$REF_FASTA" "$CLAIR3_MODEL/pileup.pt" "$CLAIR3_MODEL/full_alignment.pt")
if settings_match "$variants_dir/$SAMPLE.clair3.settings" "$call_settings" &&
    clair3_complete "$raw_vcf" "${call_inputs[@]}"; then
    printf 'Пропуск Clair3 — готов %s\n' "$raw_vcf"
else
    clair3_work="$work_dir/clair3"
    "${RUN_CLAIR3[@]}" run_clair3.sh --bam_fn="$recal_bam" --ref_fn="$REF_FASTA" \
        --threads="$THREADS" --platform=ilmn --model_path="$CLAIR3_MODEL" --ctg_name="$contigs" \
        --sample_name="$SAMPLE" --output="$clair3_work" --remove_intermediate_dir \
        > "$clair3_log" 2>&1 || fail "сбой Clair3. См. $clair3_log"
    clair3_complete "$clair3_work/merge_output.vcf.gz" ||
        fail "Clair3 не подтвердил полное слияние. См. $clair3_log"
    ensure_vcf_index "$clair3_work/merge_output.vcf.gz"
    if [[ -e $clair3_dir ]]; then
        previous=$(mktemp -d "$variants_dir/clair3.previous.XXXXXX")
        mv -- "$clair3_dir" "$previous/"
        printf 'Предыдущий результат Clair3 сохранён в %s/clair3\n' "$previous"
    fi
    mv -- "$clair3_work" "$clair3_dir"
fi
save_settings "$variants_dir/$SAMPLE.clair3.settings" "$call_settings"
ensure_vcf_index "$raw_vcf"
rm -rf -- "$clair3_dir/tmp"
if ! vcf_ready "$pass_vcf" "$raw_vcf"; then
    "${RUN_CORE[@]}" bcftools view --threads "$io_threads" --apply-filters PASS --output-type z \
        --output "$work_dir/${pass_vcf##*/}" "$raw_vcf"
    vcf_ready "$work_dir/${pass_vcf##*/}" || fail 'BCFtools не создал PASS VCF'
    mv -f -- "$work_dir/${pass_vcf##*/}" "$pass_vcf"
    rm -f -- "$pass_vcf.tbi"
fi
ensure_vcf_index "$pass_vcf"
run_jobs 2 write_variant_stats "$raw_vcf" "$pass_vcf"

# Шаг 9: общий отчёт
echo '=== Шаг 9: Итоговый MultiQC ==='
run_multiqc multiqc_report.html "${raw_qc_sources[@]}" "${trim_qc_sources[@]}" "${alignment_qc_sources[@]}" \
    "${bam_qc_sources[@]}" "$all_stats" "$pass_stats"

echo '=== Проверки итоговых файлов ==='
check_outputs
printf 'Пайплайн HG001 (%s) завершён. MultiQC: %s/multiqc_report.html\n' "$mode" "$multiqc_dir"
