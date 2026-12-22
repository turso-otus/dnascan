"""Matches the user's genotypes against ClinVar's variant_summary table."""
from __future__ import annotations

import re
from typing import Dict, Iterable, Iterator, List, Optional

from .db import Lookup
from .hits import Hit, SourceFormatError, require_columns
from .parser import Genotype

NEEDED = [
    "Type", "Name", "GeneSymbol", "ClinicalSignificance", "LastEvaluated", "RS# (dbSNP)",
    "PhenotypeList", "Assembly", "Chromosome", "ReviewStatus", "VariationID", "PositionVCF",
    "ReferenceAlleleVCF", "AlternateAlleleVCF",
]

STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
}

_SPLIT = re.compile(r"[/;,|]")
_BASES = set("ACGT")
_NO_PHENOTYPE = {"not provided", "not specified", "-", ""}
_RISK = {"risk factor", "established risk allele", "likely risk allele"}


def classify(significance: str) -> Optional[str]:
    terms = {t.strip().lower() for t in _SPLIT.split(significance)}
    if "pathogenic" in terms or "likely pathogenic" in terms:
        return "patogeeninen"
    if "drug response" in terms:
        return "lääkevaste"
    if terms & _RISK:
        return "riskitekijä"
    return None


def _phenotypes(raw: str) -> str:
    seen = []
    for part in re.split(r"[|;]", raw):
        part = part.strip()
        if part.lower() not in _NO_PHENOTYPE and part not in seen:
            seen.append(part)
    return "; ".join(seen)


def _hit(f: List[str], col: Dict[str, int], geno: Genotype, rsid: str, copies: int,
         category: str, indel: bool) -> Hit:
    variation = f[col["VariationID"]]
    significance = f[col["ClinicalSignificance"]]
    review = f[col["ReviewStatus"]]
    stars = STARS.get(review.strip().lower(), 0)
    phenotypes = _phenotypes(f[col["PhenotypeList"]])
    name = f[col["Name"]]
    return Hit(
        id="clinvar:" + variation,
        source="clinvar",
        category=category,
        title=phenotypes or name,
        gene=f[col["GeneSymbol"]],
        rsid=rsid or geno.rsid,
        genotype=geno.gt,
        copies=copies,
        evidence=stars,
        evidence_label="%d/4 tähteä" % stars,
        sort_key=float(stars),
        summary="%s · %s" % (significance, name),
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/%s/" % variation,
        detail={
            "tracked": {
                "significance": significance,
                "review_status": review,
                "phenotypes": phenotypes,
            },
            "name": name,
            "type": f[col["Type"]],
            "last_evaluated": f[col["LastEvaluated"]],
            "indel": indel,
            "probe": geno.rsid,
        },
    )


def match_clinvar(lines: Iterable[str], lookup: Lookup) -> Iterator[Hit]:
    it = iter(lines)
    header = next(it, "").rstrip("\r\n").lstrip("#").split("\t")
    col = require_columns(header, NEEDED, "ClinVar")
    c_asm, c_chrom, c_pos = col["Assembly"], col["Chromosome"], col["PositionVCF"]
    c_ref, c_alt, c_rs = col["ReferenceAlleleVCF"], col["AlternateAlleleVCF"], col["RS# (dbSNP)"]
    c_sig, c_var = col["ClinicalSignificance"], col["VariationID"]
    width = max(col.values()) + 1
    use_position = lookup.build == 37
    seen = set()
    rows_read = 0
    # rsid -> {VariationID: row} for every insertion/deletion record at an I/D probe
    indels: Dict[str, Dict[str, List[str]]] = {}

    for line in it:
        f = line.rstrip("\r\n").split("\t")
        if len(f) < width:
            continue
        rows_read += 1
        if f[c_asm] != "GRCh37":
            continue
        ref, alt = f[c_ref].upper(), f[c_alt].upper()
        rsid = "rs" + f[c_rs] if f[c_rs] not in ("-1", "", "-") else ""
        geno: Optional[Genotype] = None
        if len(ref) == 1 and len(alt) == 1 and ref in _BASES and alt in _BASES:
            if use_position:
                if f[c_pos].isdigit():
                    geno = lookup.by_pos.get((f[c_chrom], int(f[c_pos])))
            elif rsid:
                geno = lookup.by_rsid.get(rsid)
            if geno is None:
                continue
            copies = geno.gt.count(alt)
            if copies < 1:
                continue
            category = classify(f[c_sig])
            if category is None or f[c_var] in seen:
                continue
            seen.add(f[c_var])
            yield _hit(f, col, geno, rsid, copies, category, indel=False)
        elif rsid and len(ref) != len(alt) and ref not in ("NA", "") and alt not in ("NA", ""):
            geno = lookup.by_rsid.get(rsid)
            if geno is not None and not set(geno.gt) - {"I", "D"}:
                indels.setdefault(rsid, {})[f[c_var]] = f

    if rows_read == 0:
        raise SourceFormatError("ClinVar: lähdetiedostossa ei ole yhtään luettavaa riviä")

    # 23andMe reports insertions/deletions as I (longer) / D (shorter) without saying
    # which is the reference. That identifies a ClinVar record only when the rsid has
    # exactly one indel record and the user carries one of each allele.
    for rsid, records in indels.items():
        if len(records) != 1:
            continue
        geno = lookup.by_rsid[rsid]
        if set(geno.gt) != {"I", "D"}:
            continue
        (variation, f), = records.items()
        category = classify(f[c_sig])
        if category is None or variation in seen:
            continue
        seen.add(variation)
        yield _hit(f, col, geno, rsid, 1, category, indel=True)
