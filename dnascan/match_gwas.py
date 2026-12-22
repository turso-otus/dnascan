"""Matches the user's genotypes against the GWAS Catalog associations table."""
from __future__ import annotations

import hashlib
import math
import re
from typing import Dict, Iterable, Iterator

from .db import Lookup
from .hits import Hit, SourceFormatError, require_columns

NEEDED = [
    "DATE ADDED TO CATALOG", "PUBMEDID", "FIRST AUTHOR", "DATE", "DISEASE/TRAIT", "MAPPED_GENE",
    "STRONGEST SNP-RISK ALLELE", "SNPS", "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
    "OR or BETA", "95% CI (TEXT)", "MAPPED_TRAIT", "STUDY ACCESSION",
]

GENOME_WIDE = 5e-8
_RSID = re.compile(r"^rs\d+$")
_RISK = re.compile(r"^(rs\d+)-([ACGT])$")


def _evidence(mlog: float) -> int:
    if mlog >= 20:
        return 3
    if mlog >= 10:
        return 2
    return 1


def match_gwas(lines: Iterable[str], lookup: Lookup) -> Iterator[Hit]:
    it = iter(lines)
    header = next(it, "").rstrip("\r\n").split("\t")
    col = require_columns(header, NEEDED, "GWAS Catalog")
    width = max(col.values()) + 1
    c_snps, c_risk, c_p = col["SNPS"], col["STRONGEST SNP-RISK ALLELE"], col["P-VALUE"]
    # Strongest p-value seen per hit id. Hits are yielded as they are found rather than
    # collected: a full-size chip matches several hundred thousand associations.
    best: Dict[str, float] = {}

    rows_read = 0
    for line in it:
        f = line.rstrip("\r\n").split("\t")
        if len(f) < width:
            continue
        rows_read += 1
        rsid = f[c_snps].strip()
        if not _RSID.match(rsid):
            continue
        geno = lookup.by_rsid.get(rsid)
        if geno is None:
            continue
        m = _RISK.match(f[c_risk].strip())
        if not m or m.group(1) != rsid:
            continue
        allele = m.group(2)
        copies = geno.gt.count(allele)
        if copies < 1:
            continue
        p_text = f[c_p].strip()
        try:
            p = float(p_text)
        except ValueError:
            continue
        if not (0 <= p <= GENOME_WIDE):
            continue
        try:
            mlog = float(f[col["PVALUE_MLOG"]])
        except ValueError:
            mlog = -math.log10(p) if p > 0 else 300.0

        reported = f[col["DISEASE/TRAIT"]].strip()
        mapped = f[col["MAPPED_TRAIT"]].strip()
        study = f[col["STUDY ACCESSION"]].strip()
        key = "|".join((study, rsid, allele, reported))
        hid = "gwas:" + hashlib.sha1(key.encode("utf-8")).hexdigest()[:16]
        prior = best.get(hid)
        if prior is not None and prior >= mlog:
            continue
        best[hid] = mlog
        effect = f[col["OR or BETA"]].strip()
        yield Hit(
            id=hid,
            source="gwas",
            category=mapped or reported,
            title=reported,
            gene=f[col["MAPPED_GENE"]].strip(),
            rsid=rsid,
            genotype=geno.gt,
            copies=copies,
            evidence=_evidence(mlog),
            evidence_label="p = " + p_text,
            sort_key=mlog,
            summary="",
            url="https://www.ebi.ac.uk/gwas/studies/" + study,
            detail={
                "tracked": {"p_value": p_text, "effect": effect, "trait": mapped},
                "risk_allele": allele,
                "risk_freq": f[col["RISK ALLELE FREQUENCY"]].strip(),
                "effect": effect,
                "ci": f[col["95% CI (TEXT)"]].strip(),
                "pubmed": f[col["PUBMEDID"]].strip(),
                "author": f[col["FIRST AUTHOR"]].strip(),
                "date": f[col["DATE"]].strip(),
                "date_added": f[col["DATE ADDED TO CATALOG"]].strip(),
                "study": study,
            },
        )
    if rows_read == 0:
        # otherwise an empty download would turn every stored hit into "removed"
        raise SourceFormatError("GWAS Catalog: lähdetiedostossa ei ole yhtään luettavaa riviä")
