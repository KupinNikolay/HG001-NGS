# Окружения HG001 на JupyterHub

## Профиль проекта

Для прогонов HG001 и отдельных сравнений с GIAB на JupyterHub выбран профиль **`medium`** с **16 CPU, 128 ГБ RAM и лимитом 24 часа**. Каталог проекта с YAML, установленными окружениями, входными файлами и результатами хранится на постоянном томе. Команды установки используют каталог `.hg001-envs` внутри проекта. [Распределение ресурсов по этапам](../HG001_запуск_пайплайна.md#ресурсы-профиля-medium)

## Состав окружений

| Файл | Назначение |
| --- | --- |
| [core.yml](core.yml) | FastQC, Sickle, fastp и Seqtk для чтений. HISAT2 2.2.3 для картирования. SAMtools, BCFtools, BEDTools, liftOver и mosdepth для BAM, VCF и BED. GATK4 и MultiQC для обработки и QC. |
| [clair3.yml](clair3.yml) | Clair3 2.0.5 из Bioconda с CPU-сборкой PyTorch, моделью Illumina `ilmn` и пакетом нативных библиотек `clair3-illumina` для полного выравнивания. |
| [benchmark.yml](benchmark.yml) | hap.py 0.3.15 и RTG Tools с движком `vcfeval`. Bioconda устанавливает Python 2.7 для hap.py внутри этого окружения. |

Для объединённого анализа пяти групп чтений используется HISAT2 на одном FASTA GRCh38. При картировании геномной ДНК выбрать режим `--no-spliced-alignment`. [Руководство HISAT2](https://daehwankimlab.github.io/hisat2/manual/)

Базовое окружение использует Java 17 для GATK. Версия Clair3 закреплена, поскольку формат модели зависит от поколения программы. Модель `ilmn` входит в сборку Bioconda и располагается в `bin/models/ilmn` внутри окружения. [Bioconda](https://bioconda.github.io/) · [Clair3 и модели](https://github.com/HKU-BAL/Clair3#pre-trained-models) · [Пакеты hap.py](https://anaconda.org/bioconda/hap.py/files)

Qualimap подключается отдельно на этапе QC выравниваний. Для `bamqc` предусмотрен [официальный архив Qualimap 2.3](https://bitbucket.org/kokonech/qualimap/downloads/qualimap_v2.3.zip) и Java из окружения `core`. Пакет Qualimap из Bioconda подтягивает зависимости R и Bioconductor. На сервере установка `GenomeInfoDbData` из этой цепочки завершилась сетевой ошибкой и откатом транзакции. [Рецепт Qualimap в Bioconda](https://raw.githubusercontent.com/bioconda/bioconda-recipes/master/recipes/qualimap/meta.yaml)

## Установка

Перенести каталог `envs/` в папку проекта на сервере. Открыть терминал JupyterHub в корне проекта. Проверить, что `conda --version` выводит версию. Если Conda отсутствует, для пользовательской установки доступен Miniforge под архитектуру сервера. [Miniforge](https://conda-forge.org/download/)

Выполнить команды по очереди. Параметр `--prefix` задаёт место установки, а строгий приоритет каналов действует только в команде создания окружения. [Conda env create](https://docs.conda.io/projects/conda/en/latest/commands/env/create.html)

```bash
hg001_env_dir="$PWD/.hg001-envs"

CONDA_CHANNEL_PRIORITY=strict conda env create --prefix "$hg001_env_dir/core" --file envs/core.yml

CONDA_CHANNEL_PRIORITY=strict conda env create --prefix "$hg001_env_dir/clair3" --file envs/clair3.yml

CONDA_CHANNEL_PRIORITY=strict conda env create --prefix "$hg001_env_dir/benchmark" --file envs/benchmark.yml
```

Для нового терминала снова перейти в корень проекта и задать `hg001_env_dir="$PWD/.hg001-envs"`. Запускать команды через `conda run --prefix` можно сразу из терминала JupyterHub.

## Проверка установки

```bash
conda run --prefix "$hg001_env_dir/core" fastqc --version
conda list --prefix "$hg001_env_dir/core" sickle-trim
conda run --prefix "$hg001_env_dir/core" gatk --version

conda run --prefix "$hg001_env_dir/clair3" run_clair3.sh --help > /dev/null
ls -lh "$hg001_env_dir/clair3/bin/models/ilmn/pileup.pt" "$hg001_env_dir/clair3/bin/models/ilmn/full_alignment.pt"

conda run --prefix "$hg001_env_dir/benchmark" hap.py --help > /dev/null
conda run --prefix "$hg001_env_dir/benchmark" rtg vcfeval --help > /dev/null
```

Когда базовое окружение готово, запустить [FastQC на пилотной паре](../HG001_подготовка_данных.md#первый-fastqc-на-пилотных-чтениях).
