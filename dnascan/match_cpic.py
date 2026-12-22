"""Calls pharmacogene alleles from chip genotypes using CPIC's allele definitions,
then picks the CPIC drug recommendations that apply.

Chip data is unphased and covers only some defining positions, so every call
carries how much was actually checked. Nothing here asserts "normal" on the
basis of positions the chip did not measure.
"""
from __future__ import annotations

import hashlib
import re
from collections import Counter
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, FrozenSet, List, Optional, Tuple

from .db import Lookup
from .hits import Hit, SourceFormatError

REQUIRED = {
    "allele_definition": ["id", "genesymbol", "name", "matchesreferencesequence", "structuralvariation"],
    "allele_location_value": ["alleledefinitionid", "locationid", "variantallele"],
    "sequence_location": ["id", "genesymbol", "chromosomelocation", "dbsnpid"],
    "diplotype": ["genesymbol", "diplotype", "generesult", "ehrpriority", "lookupkey"],
    "recommendation": [
        "guidelineid", "drugid", "population", "implications", "drugrecommendation",
        "classification", "lookupkey",
    ],
    "drug": ["drugid", "name"],
    "guideline": ["id", "name", "url"],
}

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
}
CLASSIFICATION = {"strong": 4, "moderate": 3, "optional": 2}
NO_RESULT = "No Result"
MAX_CANDIDATES = 200
MAX_SHOWN = 12

_SNV = re.compile(r"[gm]\.\d+([ACGT])>[ACGT]")
_BASES = set("ACGT")
# star alleles that describe gene copies (*1x2, *2xN, *1≥3) and tandem arrangements (*68+*4)
_COPIES = re.compile(r"\*\w+(x(\d+|N)|≥\d+)")
_TANDEM = re.compile(r"\*\w+\+\*\w+")

ST_OK = "arvioitu"
ST_PARTIAL = "osittainen"
ST_PRESUMED = "oletus"
ST_UNCLEAR = "epäselvä"
ST_NOT_ASSESSABLE = "ei arvioitavissa"
ST_NOT_INTERPRETABLE = "ei tulkittavissa"

NOTE_STRUCTURAL = "Geenin puuttumista tai monistumista ei voi nähdä sirudatasta."
NOTE_NO_PHENOTYPE = "CPIC ei anna tälle tulokselle fenotyyppiä."
NOTE_NOT_ON_CHIP = "Yksikään geenin määrittävistä kohdista ei ole raakadatassa."
NOTE_NO_MARKERS = "Geeniä ei voi päätellä yksittäisistä geenimerkeistä."
NOTE_UNEXPLAINED = "Havaittu yhdistelmä ei vastaa mitään CPIC:n määrittelemää alleeliparia."
NOTE_ASSUMES_HIDDEN = "Tulos olettaa muutoksia kohdissa, joita siru ei mittaa."
NOTE_TOO_MANY = "Mahdollisia tulkintoja on liian monta eriteltäväksi."
NOTE_PRESUMED = (
    "Mitatuissa kohdissa ei näkynyt muutoksia, mutta kaikkea ei voitu tarkistaa. "
    "Tulos on oletus, ei todettu normaali."
)
NOTE_OTHER_EXPLANATIONS = "Sama data sopii myös muihin alleelipareihin."
NOTE_MIXED_PLOIDY = "Osassa kohdista on yksi kopio ja osassa kaksi, joten tulosta ei voi tulkita."


@dataclass
class GeneCall:
    gene: str
    status: str
    diplotypes: List[str] = field(default_factory=list)
    phenotype: Optional[str] = None
    lookup_value: Optional[str] = None
    actionable: Optional[bool] = None
    covered: int = 0
    total: int = 0
    notes: List[str] = field(default_factory=list)
    alternatives: List[Dict[str, Any]] = field(default_factory=list)
    # How far the call can be trusted:
    #   confirmed - every allele pair that fits the data gives this same result
    #   observed  - variants were seen, but other alleles could not be ruled out
    #   presumed  - nothing was seen, and not everything could be checked
    basis: Optional[str] = None
    not_excluded: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _validate(tables: Dict[str, List[dict]]) -> None:
    for name, keys in REQUIRED.items():
        rows = tables.get(name)
        if not isinstance(rows, list):
            raise SourceFormatError("CPIC: taulu %s puuttuu" % name)
        if not rows:
            # an empty table would silently turn every stored hit into "removed"
            raise SourceFormatError("CPIC: taulu %s on tyhjä" % name)
        missing = [k for k in keys if k not in rows[0]]
        if missing:
            raise SourceFormatError(
                "CPIC: taulun %s muoto on muuttunut (puuttuu: %s)" % (name, ", ".join(missing))
            )


def _actionable(priority: Optional[str]) -> Optional[bool]:
    text = (priority or "").lower()
    if "high" in text:
        return True
    if "normal" in text or "low" in text or "routine" in text:
        return False
    return None


def _natural(text: str) -> List[Any]:
    """Sort key that puts *2 before *10."""
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", text)]


def _not_excluded_note(names: List[str]) -> str:
    shown = ", ".join(names[:8])
    if len(names) > 8:
        shown += " ja %d muuta" % (len(names) - 8)
    if len(names) == 1:
        return "Ei poissuljettu: %s. Sen määrittäviä kohtia ei voitu tarkistaa." % shown
    return "Ei poissuljettu: %s. Niiden määrittäviä kohtia ei voitu tarkistaa." % shown


def _is_structural(allele: dict, gene_has_structural: bool) -> bool:
    """Whole-gene deletions, duplications and tandem arrangements (e.g. *5, *1x2, *68+*4).

    A "+" only means a tandem arrangement in genes CPIC marks as having structural
    variants; elsewhere (UGT1A1 *80+*28) it joins two small variants on one chromosome.
    """
    name = allele["name"]
    if allele["structuralvariation"] or _COPIES.search(name):
        return True
    return gene_has_structural and bool(_TANDEM.search(name))


def _location_kind(chromloc: str) -> Tuple[Optional[str], Optional[str]]:
    """Returns (kind, reference symbol) or (None, None) for positions a chip can't answer."""
    m = _SNV.search(chromloc or "")
    if m:
        return "snv", m.group(1)
    if chromloc and "del" in chromloc and "ins" not in chromloc and ">" not in chromloc:
        return "del", "I"
    return None, None


def _allele_symbols(kind: str, value: Optional[str], ref: str) -> Optional[FrozenSet[str]]:
    if value is None:
        return frozenset(ref)
    if kind == "del":
        return frozenset("D" if value.startswith("del") else "I")
    symbols = IUPAC.get(value.upper())
    return frozenset(symbols) if symbols else None


def call_genes(tables: Dict[str, List[dict]], lookup: Lookup) -> List[GeneCall]:
    _validate(tables)
    alleles_by_gene: Dict[str, List[dict]] = {}
    for a in tables["allele_definition"]:
        alleles_by_gene.setdefault(a["genesymbol"], []).append(a)
    locations_by_gene: Dict[str, List[dict]] = {}
    for loc in tables["sequence_location"]:
        locations_by_gene.setdefault(loc["genesymbol"], []).append(loc)
    values: Dict[Tuple[Any, Any], str] = {
        (v["alleledefinitionid"], v["locationid"]): v["variantallele"]
        for v in tables["allele_location_value"]
    }
    diplotypes: Dict[Tuple[str, str], dict] = {
        (d["genesymbol"], d["diplotype"]): d for d in tables["diplotype"]
    }
    return [
        _call_gene(gene, alleles, locations_by_gene.get(gene, []), values, diplotypes, lookup)
        for gene, alleles in sorted(alleles_by_gene.items())
    ]


def _call_gene(gene, alleles, locations, values, diplotypes, lookup) -> GeneCall:
    call = GeneCall(gene=gene, status=ST_NOT_ASSESSABLE, total=len(locations))
    flagged = any(a["structuralvariation"] for a in alleles)
    small = [a for a in alleles if not _is_structural(a, flagged)]
    structural = len(small) < len(alleles)
    if structural:
        call.notes.append(NOTE_STRUCTURAL)
    # CPIC lists some alleles without any defining position (NUDT15 *2). They can
    # be neither called nor ruled out, and must not be mistaken for the reference.
    callable_alleles = [
        a for a in small
        if a["matchesreferencesequence"] or any((a["id"], loc["id"]) in values for loc in locations)
    ]
    undefined = [a["name"] for a in small if a not in callable_alleles]
    if not locations:
        call.notes.append(NOTE_NO_MARKERS)
        return call

    reference = next((x for x in alleles if x["matchesreferencesequence"]), None)

    def raw(allele: dict, loc: dict) -> Optional[str]:
        """An allele's value at a position; a blank means "same as the reference allele"."""
        value = values.get((allele["id"], loc["id"]))
        if value is None and reference is not None:
            value = values.get((reference["id"], loc["id"]))
        return value

    # Which positions did the chip answer, and what does each allele carry there?
    covered: List[Tuple[str, List[FrozenSet[str]]]] = []
    hidden = [0] * len(callable_alleles)  # variants an allele needs at positions we can't see
    for loc in locations:
        kind, ref = _location_kind(loc["chromosomelocation"])
        rsid = loc["dbsnpid"]
        geno = lookup.by_rsid.get(rsid) if rsid else None
        symbols: List[Optional[FrozenSet[str]]] = []
        usable = kind is not None and geno is not None
        if usable and kind == "snv" and set(geno.gt) - _BASES:
            usable = False
        if usable and kind == "del" and set(geno.gt) - {"I", "D"}:
            usable = False
        if usable:
            symbols = [_allele_symbols(kind, raw(a, loc), ref) for a in callable_alleles]
            # an allele defined here in a way chip letters can't express hides the position
            usable = all(s is not None for s in symbols)
        if usable:
            covered.append((geno.gt, symbols))
        else:
            base = raw(reference, loc) if reference is not None else None
            base_symbols = _allele_symbols(kind, base, ref) if kind is not None else None
            for i, a in enumerate(callable_alleles):
                value = raw(a, loc)
                if value == base:
                    continue
                mine = _allele_symbols(kind, value, ref) if kind is not None else None
                if mine and base_symbols and mine & base_symbols:
                    continue  # a wobble code that still allows the reference base
                hidden[i] += 1
    call.covered = len(covered)
    if not covered:
        call.notes.append(NOTE_NOT_ON_CHIP)
        return call

    ploidies = {len(gt) for gt, _ in covered}
    if len(ploidies) > 1:
        call.status = ST_NOT_INTERPRETABLE
        call.notes.append(NOTE_MIXED_PLOIDY)
        return call
    haploid = ploidies == {1}

    observed = [gt for gt, _ in covered]
    signatures = [tuple(symbols[i] for _, symbols in covered) for i in range(len(callable_alleles))]
    feasible = [
        i for i, sig in enumerate(signatures) if all(s & set(gt) for s, gt in zip(sig, observed))
    ]

    # Every allele (pair) that explains the observed genotypes, with how many
    # unmeasured variants it would additionally require.
    explained: List[Tuple[int, Tuple[int, ...]]] = []
    if haploid:
        explained = [(hidden[i], (i,)) for i in feasible]
    else:
        for n, i in enumerate(feasible):
            for j in feasible[n:]:
                if all(
                    (gt[0] in a and gt[1] in b) or (gt[1] in a and gt[0] in b)
                    for gt, a, b in zip(observed, signatures[i], signatures[j])
                ):
                    explained.append((hidden[i] + hidden[j], (i, j)))
    if not explained:
        call.status = ST_NOT_INTERPRETABLE
        call.notes.append(NOTE_UNEXPLAINED)
        return call

    names = [a["name"] for a in callable_alleles]
    ref_index = callable_alleles.index(reference) if reference in callable_alleles else None

    def variants(members: Tuple[int, ...]) -> Tuple[int, ...]:
        return tuple(sorted(i for i in members if i != ref_index))

    # Prefer explanations that assume nothing about positions the chip did not measure,
    # and among those the ones that don't add a variant allele the data doesn't need.
    fewest = min(cost for cost, _ in explained)
    cheapest = [members for cost, members in explained if cost == fewest]
    variant_sets = {variants(m) for m in cheapest}

    def needs_extra_allele(members: Tuple[int, ...]) -> bool:
        mine = Counter(variants(members))
        return any(
            len(other) < sum(mine.values()) and not (Counter(other) - mine)
            for other in variant_sets
        )

    chosen = [m for m in cheapest if not needs_extra_allele(m)]
    used = {i for members in chosen for i in members}

    # CPIC defines some genes' alleles one variant at a time (DPYD, CFTR, RYR1), and such
    # variants can share a chromosome. Two called alleles therefore leave "no room" only
    # on paper: an allele that needs a variant at an unmeasured position stays possible
    # unless one of its measured defining positions shows that its variant is absent.
    ref_signature = signatures[ref_index] if ref_index is not None else None

    def unchecked(i: int) -> bool:
        if i in used or not hidden[i]:
            return False
        return all(
            symbols & set(gt)
            for n, (symbols, gt) in enumerate(zip(signatures[i], observed))
            if ref_signature is None or symbols != ref_signature[n]
        )

    stacked = {i for i in range(len(callable_alleles)) if unchecked(i)}
    others = ({i for _, members in explained for i in members} | stacked) - used
    call.not_excluded = sorted({names[i] for i in others} | set(undefined), key=_natural)
    if fewest:
        call.notes.append(NOTE_ASSUMES_HIDDEN)
    if call.not_excluded:
        call.notes.append(_not_excluded_note(call.not_excluded))
    if len(chosen) > MAX_CANDIDATES:
        call.status = ST_UNCLEAR
        call.notes.append(NOTE_TOO_MANY)
        return call

    def resolve(members: Tuple[int, ...]) -> Tuple[str, Optional[dict]]:
        pair = sorted((names[i] for i in members), key=_natural)
        for key in ("/".join(pair), "/".join(reversed(pair))):
            row = diplotypes.get((gene, key))
            if row is not None:
                return key, row
        return "/".join(pair), None

    def lookup_value(row: Optional[dict]) -> Optional[str]:
        return (row["lookupkey"] or {}).get(gene) if row is not None else None

    # sorted so that the stored result does not depend on the order CPIC lists alleles in
    resolved = sorted((resolve(m) for m in chosen), key=lambda item: _natural(item[0]))
    call.diplotypes = [label for label, _ in resolved][:MAX_SHOWN]
    lookup_values = {lookup_value(row) for _, row in resolved}
    if len(lookup_values) > 1:
        call.status = ST_UNCLEAR
        seen = set()
        for label, row in resolved:
            item = (label, row["generesult"] if row is not None else None)
            if item not in seen and len(call.alternatives) < MAX_SHOWN:
                seen.add(item)
                call.alternatives.append({"diplotype": item[0], "phenotype": item[1]})
        return call

    first = next((row for _, row in resolved if row is not None), None)
    if first is not None:
        call.phenotype = first["generesult"]
        call.lookup_value = lookup_values.pop()
        flags = {_actionable(row["ehrpriority"]) for _, row in resolved if row is not None}
        call.actionable = True if True in flags else (False if flags == {False} else None)
    else:
        call.notes.append(NOTE_NO_PHENOTYPE)

    if first is not None:
        same_result = all(lookup_value(resolve(m)[1]) == call.lookup_value for _, m in explained)
    else:
        same_result = len(explained) == 1  # no phenotype to compare, so the pair itself must be unique
    everything_agrees = same_result and not structural and not undefined and not stacked
    if everything_agrees:
        call.basis, call.status = "confirmed", ST_OK
    elif ref_index is not None and used == {ref_index}:
        call.basis, call.status = "presumed", ST_PRESUMED
        call.notes.append(NOTE_PRESUMED)
    else:
        call.basis, call.status = "observed", ST_PARTIAL
        if not call.not_excluded and not structural:
            call.notes.append(NOTE_OTHER_EXPLANATIONS)
    return call


def _implications(value: Any) -> str:
    if isinstance(value, dict):
        return "; ".join("%s: %s" % (g, value[g]) for g in sorted(value))
    return str(value or "")


def match_cpic(tables: Dict[str, List[dict]], lookup: Lookup) -> Tuple[List[Hit], List[GeneCall]]:
    calls = call_genes(tables, lookup)
    by_gene = {c.gene: c for c in calls}
    drugs = {d["drugid"]: d["name"] for d in tables["drug"]}
    guidelines = {g["id"]: g for g in tables["guideline"]}

    def user_key(gene: str) -> str:
        # A presumed, unclear or uninterpretable gene counts as "not tested".
        c = by_gene.get(gene)
        if c is None or c.basis not in ("confirmed", "observed") or c.lookup_value is None:
            return NO_RESULT
        return c.lookup_value

    hits: List[Hit] = []
    seen = set()
    for rec in tables["recommendation"]:
        key = rec["lookupkey"] or {}
        if not key:
            continue
        mine = {g: user_key(g) for g in key}
        if any(mine[g] != v for g, v in key.items()):
            continue
        genes = sorted(key)
        called = [g for g in genes if mine[g] != NO_RESULT]
        missing = [g for g in genes if mine[g] == NO_RESULT]
        if not called:
            continue
        flags = [by_gene[g].actionable for g in called]
        actionable = True if True in flags else (None if None in flags else False)
        confirmed = not missing and all(by_gene[g].basis == "confirmed" for g in called)
        if actionable is False and not confirmed:
            # "No change needed" is only worth saying when every gene behind the
            # recommendation was actually determined.
            continue
        hid = "cpic:" + hashlib.sha1(
            ("%s|%s|%s" % (rec["guidelineid"], rec["drugid"], rec["population"])).encode("utf-8")
        ).hexdigest()[:16]
        if hid in seen:
            continue
        seen.add(hid)

        diplotype = "; ".join(
            "%s %s" % (g, " tai ".join(by_gene[g].diplotypes[:4])) for g in called
        )
        phenotype = {g: by_gene[g].phenotype for g in called}
        classification = str(rec["classification"] or "")
        evidence = CLASSIFICATION.get(classification.strip().lower(), 1)
        uncertain = not confirmed
        implications = _implications(rec["implications"])
        guideline = guidelines.get(rec["guidelineid"], {})
        hits.append(
            Hit(
                id=hid,
                source="cpic",
                category=" + ".join(genes),
                title=drugs.get(rec["drugid"], str(rec["drugid"])),
                gene=", ".join(genes),
                rsid="",
                genotype=diplotype,
                copies=None,
                evidence=evidence,
                evidence_label="CPIC: " + classification,
                sort_key=float(evidence + (10 if actionable else 0)),
                summary=str(rec["drugrecommendation"] or ""),
                url=guideline.get("url") or "https://cpicpgx.org/guidelines/",
                detail={
                    "tracked": {
                        "diplotype": diplotype,
                        "phenotype": phenotype,
                        "implications": implications,
                        "recommendation": str(rec["drugrecommendation"] or ""),
                        "classification": classification,
                    },
                    "implications": implications,
                    "population": rec["population"],
                    "guideline": guideline.get("name", ""),
                    "comments": rec.get("comments") or "",
                    "actionable": actionable,
                    "uncertain": uncertain,
                    "missing_genes": missing,
                    "gene_status": {g: by_gene[g].status if g in by_gene else ST_NOT_ASSESSABLE for g in genes},
                },
            )
        )
    return hits, calls
