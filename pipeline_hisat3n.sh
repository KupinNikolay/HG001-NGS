#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
source ./config.conf

experiment="$PWD/experiments/hisat3n_ct"
wes_input="$PWD/experiments/nextera_L001"
hisat3n_env="$PWD/.hg001-envs/hisat3n"
index_dir="$DIR_REF/hisat3n_ct"
index_prefix="$index_dir/GRCh38"
work_dir="$experiment/.mapping.work"
bam_prefix="$experiment/$SAMPLE.WGS_WES.hisat3n"
merged_bam="$bam_prefix.sorted.bam"
markdup_bam="$bam_prefix.markdup.bam"
metrics="$experiment/$SAMPLE.markduplicates.metrics.txt"
recal_table="$experiment/$SAMPLE.WGS_WES.recal.table"
base_change=C,T
max_seeds=20

RUN_CORE=(conda run --no-capture-output --prefix "$CORE_ENV")
RUN_3N=(conda run --no-capture-output --prefix "$hisat3n_env")

fail() {
    printf 'Ошибка: %s\n' "$*" >&2
    exit 1
}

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

bam_ready() {
    file_ready "$@" && "${RUN_CORE[@]}" samtools quickcheck "$1"
}

read_manifest() {
    local manifest=$1 kind=$2 expected_count=$3 count=0
    local header sample run flowcell library lane part barcode r1 url md5 bytes r2 rest key group
    {
        IFS= read -r header
        [[ ${header%%$'\t'*} == sample ]] || fail "ожидается TSV-манифест: $manifest"
        while IFS=$'\t' read -r sample run flowcell library lane part barcode r1 url md5 bytes r2 rest || [[ -n $sample ]]; do
            [[ -n $sample ]] || continue
            [[ $sample == "$SAMPLE" ]] || fail "неожиданный образец $sample в $manifest"
            key="${library}_${lane}_${part}"
            group="$flowcell.$lane.$library"
            [[ $key =~ ^[[:alnum:]_.-]+$ && $group =~ ^[[:alnum:]_.-]+$ ]] ||
                fail "некорректное имя части или группы в $manifest: $key, $group"
            [[ ! ${reads1[$key]+exists} ]] || fail "в манифестах повторяется $key"
            if [[ $kind == wgs ]]; then
                [[ $r1 == *.fastq.gz && $r2 == *.fastq.gz && $r1 != */* && $r2 != */* ]] ||
                    fail "нужны имена двух FASTQ для $key"
                reads1[$key]="$DIR_RAW/$r1"
                reads2[$key]="$DIR_RAW/$r2"
            else
                reads1[$key]="$wes_input/R1.trim.fastq.gz"
                reads2[$key]="$wes_input/R2.trim.fastq.gz"
            fi
            require_files "${reads1[$key]}" "${reads2[$key]}"
            dataset_inputs+=("${reads1[$key]}" "${reads2[$key]}")
            if [[ ! ${group_parts[$group]+exists} ]]; then
                groups+=("$group")
                group_kind[$group]=$kind
                group_library[$group]=$library
                group_unit[$group]="$flowcell.$lane.$barcode"
            fi
            group_parts[$group]+=" $key"
            count=$((count + 1))
        done
    } < "$manifest"
    (( count == expected_count )) || fail "ожидалось $expected_count пар FASTQ в $manifest, найдено $count"
}

index_ready() {
    local prefix=$1 suffix=$2 conversion part
    for conversion in CT GA; do
        for part in {1..8}; do
            file_ready "$prefix.3n.$conversion.$part.$suffix" "$REF_FASTA" || return 1
        done
    done
}

prepare_index() {
    if index_ready "$index_prefix" ht2 || index_ready "$index_prefix" ht2l; then
        printf 'Пропуск построения индекса — готов %s\n' "$index_prefix"
        return
    fi
    echo '=== Индекс HISAT-3N для GRCh38 ==='
    mkdir -p -- "$work_dir/index" "$index_dir"
    local staged="$work_dir/index/GRCh38"
    "${RUN_3N[@]}" hisat-3n-build -p "$THREADS" --base-change "$base_change" "$REF_FASTA" "$staged" \
        > "$experiment/hisat3n-build.log" 2>&1 || fail "сбой сборки индекса. См. $experiment/hisat3n-build.log"
    index_ready "$staged" ht2 || index_ready "$staged" ht2l ||
        fail "HISAT-3N не записал 16 частей индекса. См. $experiment/hisat3n-build.log"
    rm -f -- "$index_prefix".3n.{CT,GA}.{1..8}.{ht2,ht2l}
    mv -- "$staged".3n.* "$index_dir/"
}

trim_wgs_part() {
    local key=$1 scratch=$2
    "${RUN_CORE[@]}" sickle pe -f "${reads1[$key]}" -r "${reads2[$key]}" \
        -t sanger -q "$SICKLE_QUALITY" -l "$SICKLE_MIN_LENGTH" -g \
        -o "$scratch/$key.R1.fastq.gz" -p "$scratch/$key.R2.fastq.gz" \
        -s "$scratch/$key.singletons.fastq.gz" > "$experiment/qc/$key.sickle.log" 2>&1
}

wait_trimming() {
    local pid failed=0
    for pid; do
        wait "$pid" || failed=1
    done
    (( failed == 0 )) || fail "сбой Sickle. См. $experiment/qc/*.sickle.log"
}

align_group() {
    local group=$1 bam=$2 log="$experiment/qc/$1.hisat3n.log"
    local key scratch="$work_dir/$1" mates1 mates2 max_insert="$WES_MAX_INSERT"
    local -a parts=() inputs=("$settings_file" "$REF_FASTA" "$WGS_MANIFEST" "$WES_MANIFEST")
    local -a r1=() r2=() jobs=()
    read -r -a parts <<< "${group_parts[$group]}"
    for key in "${parts[@]}"; do
        inputs+=("${reads1[$key]}" "${reads2[$key]}")
    done
    if bam_ready "$bam" "${inputs[@]}" && file_ready "$log" "${inputs[@]}"; then
        printf 'Пропуск картирования — готов %s\n' "$group"
        return
    fi

    printf 'Картирование %s\n' "$group"
    mkdir -p -- "$scratch"
    if [[ ${group_kind[$group]} == wgs ]]; then
        max_insert=$WGS_MAX_INSERT
        for key in "${parts[@]}"; do
            trim_wgs_part "$key" "$scratch" &
            jobs+=("$!")
            if (( ${#jobs[@]} == THREADS )); then
                wait_trimming "${jobs[@]}"
                jobs=()
            fi
            r1+=("$scratch/$key.R1.fastq.gz")
            r2+=("$scratch/$key.R2.fastq.gz")
        done
        wait_trimming "${jobs[@]}"
    else
        key=${parts[0]}
        r1+=("${reads1[$key]}")
        r2+=("${reads2[$key]}")
    fi
    require_files "${r1[@]}" "${r2[@]}"
    mates1=$(IFS=,; printf '%s' "${r1[*]}")
    mates2=$(IFS=,; printf '%s' "${r2[*]}")
    "${RUN_3N[@]}" hisat-3n -p "$map_threads" --base-change "$base_change" --no-repeat-index \
        --no-spliced-alignment --max-seeds "$max_seeds" \
        -X "$max_insert" -x "$index_prefix" -1 "$mates1" -2 "$mates2" \
        --rg-id "$group" --rg "SM:$SAMPLE" --rg "LB:${group_library[$group]}" \
        --rg PL:ILLUMINA --rg "PU:${group_unit[$group]}" --new-summary 2> "$log" \
        | "${RUN_CORE[@]}" samtools sort -@ "$sort_threads" -m "$SORT_MEM" \
            -T "$scratch/sort" -o "$scratch/alignments.bam" - ||
        fail "сбой картирования или сортировки для $group. См. $log"
    bam_ready "$scratch/alignments.bam" || fail "BAM выравниваний не готов: $group"
    mv -f -- "$scratch/alignments.bam" "$bam"
    rm -rf -- "$scratch"
}

echo '=== Проверки входных данных ==='
command -v conda > /dev/null || fail 'conda не найдена в PATH'
command -v flock > /dev/null || fail 'flock не найдена в PATH'
require_files "$REF_FASTA" "$REF_FASTA.fai" "${REF_FASTA%.*}.dict" "$WGS_MANIFEST" "$WES_MANIFEST" \
    "$CORE_ENV/conda-meta/history" "$hisat3n_env/conda-meta/history" \
    "$CLAIR3_ENV/conda-meta/history" "$CLAIR3_MODEL/pileup.pt" "$CLAIR3_MODEL/full_alignment.pt" \
    .hg001-envs/benchmark/conda-meta/history \
    "$KNOWN_SNPS" "$KNOWN_SNPS.tbi" "$KNOWN_INDELS" "$KNOWN_INDELS.tbi" \
    benchmark/main/HG001.panel_giab.GRCh38.bed HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi ./pipeline_nextera.sh

declare -A reads1=() reads2=() group_parts=() group_kind=() group_library=() group_unit=()
groups=()
dataset_inputs=("$REF_FASTA" "$WGS_MANIFEST" "$WES_MANIFEST")
read_manifest "$WGS_MANIFEST" wgs 22
(( ${#groups[@]} == 4 )) || fail 'ожидалось четыре группы WGS'
read_manifest "$WES_MANIFEST" wes 1
(( ${#groups[@]} == 5 )) || fail 'ожидалось пять групп WGS + WES'

(( THREADS >= 2 && SORT_THREADS >= 0 )) || fail 'проверь THREADS и SORT_THREADS в config.conf'
io_threads=$((THREADS - 1))
input_reserve=$((THREADS > 2 ? 1 : 0))
sort_limit=$((THREADS - input_reserve - 2))
sort_threads=$((SORT_THREADS < sort_limit ? SORT_THREADS : sort_limit))
map_threads=$((THREADS - sort_threads - input_reserve - 1))
mkdir -p -- "$experiment/aligned" "$experiment/qc"
exec {lock_fd}>>"$experiment/.mapping.lock"
flock -n "$lock_fd" || fail 'пайплайн HISAT-3N уже запущен'
rm -rf -- "$work_dir"
trap 'rm -rf -- "$work_dir"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
mkdir -p -- "$work_dir"

mapping_settings="$base_change|$max_seeds|$REF_FASTA|$SICKLE_QUALITY|$SICKLE_MIN_LENGTH|$WGS_MAX_INSERT|$WES_MAX_INSERT"
settings_file="$experiment/.mapping.settings"
if [[ ! -s $settings_file || $(<"$settings_file") != "$mapping_settings" ]]; then
    printf '%s\n' "$mapping_settings" > "$work_dir/mapping.settings"
    mv -f -- "$work_dir/mapping.settings" "$settings_file"
fi
dataset_inputs+=("$settings_file")

group_bams=()
for group in "${groups[@]}"; do
    group_bams+=("$experiment/aligned/$group.hisat3n.bam")
done

if ! bam_ready "$markdup_bam" "${dataset_inputs[@]}" || ! file_ready "$metrics" "${dataset_inputs[@]}"; then
    if ! bam_ready "$merged_bam" "${dataset_inputs[@]}"; then
        prepare_index
        echo '=== HISAT-3N и объединение пяти групп ==='
        for i in "${!groups[@]}"; do
            align_group "${groups[$i]}" "${group_bams[$i]}"
        done
        "${RUN_CORE[@]}" samtools merge -@ "$io_threads" -o "$work_dir/merged.bam" "${group_bams[@]}"
        bam_ready "$work_dir/merged.bam" || fail 'объединённый BAM не готов'
        mv -f -- "$work_dir/merged.bam" "$merged_bam"
    fi
    rm -f -- "${group_bams[@]}"

    echo '=== Подготовка флагов BAM для Picard ==='
    # HTSJDK в строгом режиме отвергает вторичные записи для некартированных чтений.
    sam_flags_log="$experiment/qc/$SAMPLE.hisat3n.sam_flags.log"
    unmapped_secondary=$("${RUN_CORE[@]}" samtools view -@ "$io_threads" -c -f 0x104 "$merged_bam") ||
        fail "сбой подсчёта флагов в $merged_bam"
    [[ $unmapped_secondary =~ ^[0-9]+$ ]] || fail 'SAMtools не вернул число записей с флагами 0x104'
    printf 'Записей с флагами 0x4 и 0x100 перед фильтрацией: %s\n' "$unmapped_secondary" | tee -a "$sam_flags_log"
    if (( unmapped_secondary > 0 )); then
        filtered_bam="$work_dir/picard-ready.bam"
        "${RUN_CORE[@]}" samtools view -@ "$io_threads" -b -G 0x104 -o "$filtered_bam" "$merged_bam" ||
            fail "сбой фильтрации флагов в $merged_bam"
        bam_ready "$filtered_bam" || fail 'после фильтрации флагов BAM не готов'
        mv -f -- "$filtered_bam" "$merged_bam"
        printf 'Удалено записей с обоими флагами: %s\n' "$unmapped_secondary" | tee -a "$sam_flags_log"
    fi

    echo '=== MarkDuplicates ==='
    "${RUN_CORE[@]}" gatk --java-options "$MARKDUP_JAVA_MEM -XX:ActiveProcessorCount=$THREADS" MarkDuplicates \
        -I "$merged_bam" -O "$work_dir/marked.bam" -M "$work_dir/duplicates.txt" \
        --CREATE_INDEX true --TMP_DIR "$work_dir" > "$experiment/markduplicates.log" 2>&1 ||
        fail "сбой MarkDuplicates. См. $experiment/markduplicates.log"
    bam_ready "$work_dir/marked.bam" || fail 'BAM с пометками дубликатов не готов'
    require_files "$work_dir/duplicates.txt"
    rm -f -- "$markdup_bam.bai"
    mv -f -- "$work_dir/marked.bam" "$markdup_bam"
    mv -f -- "$work_dir/duplicates.txt" "$metrics"
    for index in "$work_dir/marked.bai" "$work_dir/marked.bam.bai"; do
        if [[ -s $index ]]; then
            mv -f -- "$index" "$markdup_bam.bai"
            break
        fi
    done
else
    printf 'Пропуск картирования и MarkDuplicates — готов %s\n' "$markdup_bam"
fi
if ! file_ready "$markdup_bam.bai" "$markdup_bam"; then
    "${RUN_CORE[@]}" samtools index -@ "$io_threads" "$markdup_bam" "$work_dir/marked.bai"
    require_files "$work_dir/marked.bai"
    mv -f -- "$work_dir/marked.bai" "$markdup_bam.bai"
fi
rm -f -- "$merged_bam"

flagstat="$experiment/qc/$SAMPLE.flagstat.txt"
if ! file_ready "$flagstat" "$markdup_bam"; then
    "${RUN_CORE[@]}" samtools flagstat -@ "$io_threads" "$markdup_bam" > "$work_dir/flagstat.txt"
    require_files "$work_dir/flagstat.txt"
    mv -f -- "$work_dir/flagstat.txt" "$flagstat"
fi

echo '=== BaseRecalibrator ==='
if ! file_ready "$recal_table" "$markdup_bam" "$REF_FASTA" "$KNOWN_SNPS" "$KNOWN_INDELS" ||
    ! grep -Fq '#:GATKTable:RecalTable2:' "$recal_table"; then
    "${RUN_CORE[@]}" gatk --java-options "$JAVA_MEM -XX:ActiveProcessorCount=2" BaseRecalibrator \
        --tmp-dir "$work_dir" -R "$REF_FASTA" -I "$markdup_bam" \
        --known-sites "$KNOWN_SNPS" --known-sites "$KNOWN_INDELS" -O "$work_dir/recal.table" \
        > "$experiment/baserecalibrator.log" 2>&1 ||
        fail "сбой BaseRecalibrator. См. $experiment/baserecalibrator.log"
    grep -Fq '#:GATKTable:RecalTable2:' "$work_dir/recal.table" || fail 'GATK не записал таблицу BQSR'
    mv -f -- "$work_dir/recal.table" "$recal_table"
else
    printf 'Пропуск BaseRecalibrator — готова %s\n' "$recal_table"
fi

bash pipeline_nextera.sh hisat3n
summary="$experiment/benchmark/$SAMPLE.panel_giab.summary.csv"
file_ready "$summary" "$markdup_bam" "$recal_table" ||
    fail "нет актуальной сводки HISAT-3N: $summary. Проверьте, что загружен pipeline_nextera.sh с режимом hisat3n"
