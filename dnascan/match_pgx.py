"""Matches the user's genotypes against ClinPGx (formerly PharmGKB) clinical annotations.

Only annotations tied to a single rsid are used. Star-allele annotations are
handled through CPIC in match_cpic.
"""
from __future__ import annotations

import re
from typing import Dict, Iterable, Iterator

from .db import Lookup
from .hits import Hit, SourceFormatError, require_columns

ANN_NEEDED = [
    "Clinical Annotation ID", "Variant/Haplotypes", "Gene", "Level of Evidence",
    "Phenotype Category", "Drug(s)", "Phenotype(s)", "URL",
]
ALLELE_NEEDED = ["Clinical Annotation ID", "Genotype/Allele", "Annotation Text"]

LEVELS = {"1A": 4, "1B": 4, "2A": 3, "2B": 3, "3": 2, "4": 1}
_RSID = re.compile(r"^rs\d+$")
_GT = re.compile(r"^[ACGT]{1,2}$")


def _key(gt: str) -> str:
    return "".join(sorted(gt))


def match_pgx(
    annotation_lines: Iterable[str], allele_lines: Iterable[str], lookup: Lookup
) -> Iterator[Hit]:
    ann_it = iter(annotation_lines)
    col = require_columns(next(ann_it, "").rstrip("\r\n").split("\t"), ANN_NEEDED, "ClinPGx")
    width = max(col.values()) + 1
    wanted: Dict[str, list] = {}
    rows_read = 0
    for line in ann_it:
        f = line.rstrip("\r\n").split("\t")
        if len(f) < width:
            continue
        rows_read += 1
        rsid = f[col["Variant/Haplotypes"]].strip()
        if _RSID.match(rsid) and rsid in lookup.by_rsid:
            wanted[f[col["Clinical Annotation ID"]]] = f

    allele_it = iter(allele_lines)
    acol = require_columns(next(allele_it, "").rstrip("\r\n").split("\t"), ALLELE_NEEDED, "ClinPGx")
    awidth = max(acol.values()) + 1
    if rows_read == 0:
        raise SourceFormatError("ClinPGx: annotaatiotiedostossa ei ole yhtään luettavaa riviä")
    allele_rows = 0
    for line in allele_it:
        f = line.rstrip("\r\n").split("\t")
        if len(f) < awidth:
            continue
        allele_rows += 1
        aid = f[acol["Clinical Annotation ID"]]
        ann = wanted.get(aid)
        if ann is None:
            continue
        gt = f[acol["Genotype/Allele"]].strip().upper()
        if not _GT.match(gt):
            continue
        rsid = ann[col["Variant/Haplotypes"]].strip()
        geno = lookup.by_rsid[rsid]
        if _key(gt) != _key(geno.gt):
            continue
        del wanted[aid]  # one genotype row per annotation can match
        level = ann[col["Level of Evidence"]].strip()
        drugs = ann[col["Drug(s)"]].strip()
        text = f[acol["Annotation Text"]].strip()
        score = LEVELS.get(level, 0)
        yield Hit(
            id="pgx:" + aid,
            source="pgx",
            category=ann[col["Phenotype Category"]].strip(),
            title=drugs,
            gene=ann[col["Gene"]].strip(),
            rsid=rsid,
            genotype=geno.gt,
            copies=None,
            evidence=score,
            evidence_label="Taso " + level,
            sort_key=float(score),
            summary=text,
            url=ann[col["URL"]].strip(),
            detail={
                "tracked": {"level": level, "text": text, "drugs": drugs},
                "phenotypes": ann[col["Phenotype(s)"]].strip(),
            },
        )
    if allele_rows == 0:
        raise SourceFormatError("ClinPGx: genotyyppitiedostossa ei ole yhtään luettavaa riviä")
