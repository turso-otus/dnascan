"""Reads a 23andMe raw data export (tab-separated: rsid, chromosome, position, genotype)."""
from __future__ import annotations

import re
from typing import Iterable, List, NamedTuple, Optional, Tuple


class Genotype(NamedTuple):
    rsid: str
    chrom: str
    pos: int
    gt: str


class ParseError(ValueError):
    pass


NOT_23ANDME = "Tiedosto ei näytä 23andMe-raakadatalta"

_BUILD = re.compile(r"build\s+(\d+)", re.IGNORECASE)
_GT = re.compile(r"^[ACGTID]{1,2}$")
_CHROMS = {str(n) for n in range(1, 23)} | {"X", "Y", "MT"}
_MAX_BAD_SHARE = 0.05


def parse_23andme(lines: Iterable[str]) -> Tuple[Optional[int], List[Genotype]]:
    build: Optional[int] = None
    rows: List[Genotype] = []
    data_lines = 0
    bad = 0
    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            if build is None:
                m = _BUILD.search(line)
                if m:
                    build = int(m.group(1))
            continue
        data_lines += 1
        parts = line.split("\t")
        if len(parts) != 4:
            bad += 1
            continue
        rsid, chrom, pos, gt = (p.strip() for p in parts)
        gt = gt.upper()
        chrom = chrom.upper()
        if gt in ("--", ""):
            continue  # no-call: a valid row with nothing to compare
        if not pos.isdigit() or chrom not in _CHROMS or not _GT.match(gt) or not rsid:
            bad += 1
            continue
        rows.append(Genotype(rsid, chrom, int(pos), gt))
    if not rows or bad > data_lines * _MAX_BAD_SHARE:
        raise ParseError(NOT_23ANDME)
    return build, rows
