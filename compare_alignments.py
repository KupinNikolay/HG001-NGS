"""Сравнить первичные выравнивания HG001 в двух региональных выгрузках SAM."""

import re
import sys
from pathlib import Path
from typing import NamedTuple


# Координаты samtools view, обе границы включены.
WINDOWS = [(30000001, 32000000), (40000001, 42000000)]


class Alignment(NamedTuple):
    start: int
    reverse: bool
    cigar: str


def read_sam(path):
    reads = {}
    ambiguous = set()
    with path.open(encoding="utf-8") as sam:
        for line in sam:
            if line.startswith("@"):
                continue
            name, flag, chrom, pos, _, cigar, _ = line.split("\t", 6)
            flag = int(flag)
            if flag & 0x904:
                continue
            if chrom != "chr21" or cigar == "*":
                raise ValueError(f"{path}: ожидалось выравнивание на chr21 для {name}")
            mate = flag & 0xC0  # 0x40 для R1, 0x80 для R2
            if mate not in (0x40, 0x80):
                raise ValueError(f"{path}: не удалось определить R1/R2 для {name}")
            key = (name, mate)
            if key in reads:
                ambiguous.add(key)
            reads[key] = Alignment(int(pos), bool(flag & 0x10), cigar)
    if not reads:
        raise ValueError(f"{path}: нет первичных выравниваний")
    print(f"{path.name}: разных концов {len(reads)}, с несколькими первичными записями {len(ambiguous)}")
    return reads, ambiguous


def aligned_bases(alignment, start, end):
    """Число оснований чтения, выровненных на интервал, включая несовпадения."""
    pos = alignment.start
    count = 0
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", alignment.cigar):
        length = int(length)
        if op in "M=X":
            count += max(0, min(pos + length, end + 1) - max(pos, start))
        if op in "M=XDN":
            pos += length
    return count


def compare(hisat_path, novo_path):
    hisat, repeated_hisat = read_sam(hisat_path)
    novo, repeated_novo = read_sam(novo_path)
    excluded = repeated_hisat | repeated_novo
    shared = (hisat.keys() & novo.keys()) - excluded
    missing = (hisat.keys() - novo.keys()) - excluded
    print(f"Общих однозначно сопоставленных концов: {len(shared)}")
    print(f"Концов HISAT2 без соответствия в срезе Novoalign: {len(missing)}")
    if not shared:
        raise ValueError("Нет общих концов. Проверьте имена чтений и интервалы.")

    def report(label, count):
        print(f"{label}: {count} / {len(shared)} ({count / len(shared):.2%})")

    report("Совпадает POS", sum(hisat[k].start == novo[k].start for k in shared))
    report("Совпадает цепь", sum(hisat[k].reverse == novo[k].reverse for k in shared))
    report("Совпадает CIGAR", sum(hisat[k].cigar == novo[k].cigar for k in shared))
    report("Совпадают POS, цепь и CIGAR", sum(hisat[k] == novo[k] for k in shared))
    for start, end in WINDOWS:
        print(f"Средняя глубина по общим концам, chr21:{start}-{end}")
        for label, reads in [("HISAT2", hisat), ("Novoalign", novo)]:
            bases = sum(aligned_bases(reads[k], start, end) for k in shared)
            print(f"  {label}: {bases / (end - start + 1):.4f}x")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Запуск: python compare_alignments.py hisat2.sam novoalign.sam")
    try:
        compare(Path(sys.argv[1]), Path(sys.argv[2]))
    except (OSError, ValueError) as error:
        sys.exit(str(error))
