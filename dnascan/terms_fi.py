"""Finnish names for the fixed vocabulary of the sources, and for trait names.

The trait glossary (traits_fi.tsv) was written from the public vocabulary of the
GWAS Catalog and ClinPGx as a whole, most frequent terms first. It was not made
from any one person's hits, and nothing is ever sent anywhere to be translated.
"""
from __future__ import annotations

import os
import re
from functools import lru_cache
from typing import Dict, Iterable, List, Optional, Tuple

Glossary = Dict[str, Tuple[str, str]]  # lower-cased English term -> (Finnish name, "lab" | "trait")

GLOSSARY_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "traits_fi.tsv")

_SAMPLES = {
    "blood": "veressä", "blood serum": "seerumissa", "blood plasma": "plasmassa",
    "serum": "seerumissa", "plasma": "plasmassa", "urine": "virtsassa",
    "cerebrospinal fluid": "aivo-selkäydinnesteessä", "saliva": "syljessä",
}
_AMOUNT_OF = re.compile(
    r"^(?:amount|levels?|concentration) of (.+?)(?: in (%s))?$"
    % "|".join(sorted(_SAMPLES, key=len, reverse=True)),
    re.IGNORECASE,
)
_SUFFIXES = (
    (" measurement", "mittaus"), (" amount", "pitoisuus"), (" levels", "pitoisuus"),
    (" level", "pitoisuus"), (" concentration", "pitoisuus"), (" count", "määrä"),
    (" ratio", "suhde"), (" percentage", "osuus"),
)
# lipoprotein subfractions are listed without the word "measurement": "total lipids in large HDL"
_LIPOPROTEIN = re.compile(r" in (?:[a-z ]+ )?(?:HDL|LDL|VLDL|IDL|chylomicrons)$", re.IGNORECASE)
# "asthma exacerbation measurement" and "pain level" are named like measurements but are
# clinical or behavioural traits; a word like these in the name keeps them out of the filter
_CLINICAL = re.compile(
    r"\b(?:severity|symptoms?|exacerbations?|dependence|use|usage|consumption|intake|susceptibility|"
    r"behaviou?rs?|score|pattern|feeling|pain|height|response|risk|onset|duration|frequency|"
    r"quality|ability|performance|preference|liking)\b",
    re.IGNORECASE,
)
_PARTS = re.compile(r"\s*[/;,|]\s*")

SIGNIFICANCE = {
    "pathogenic": "tautia aiheuttava",
    "likely pathogenic": "todennäköisesti tautia aiheuttava",
    "pathogenic, low penetrance": "tautia aiheuttava, matala penetranssi",
    "likely pathogenic, low penetrance": "todennäköisesti tautia aiheuttava, matala penetranssi",
    "drug response": "lääkevaste",
    "risk factor": "riskitekijä",
    "established risk allele": "vahvistettu riskialleeli",
    "likely risk allele": "todennäköinen riskialleeli",
    "uncertain risk allele": "epävarma riskialleeli",
    "uncertain significance": "merkitys epäselvä",
    "conflicting classifications of pathogenicity": "ristiriitaiset luokitukset",
    "benign": "hyvänlaatuinen",
    "likely benign": "todennäköisesti hyvänlaatuinen",
    "association": "yhteys",
    "protective": "suojaava",
    "affects": "vaikuttaa ominaisuuteen",
    "other": "muu",
    "not provided": "ei annettu",
}
REVIEW_STATUS = {
    "practice guideline": "hoitosuositus",
    "reviewed by expert panel": "asiantuntijapaneelin tarkistama",
    "criteria provided, multiple submitters, no conflicts": "useita lähettäjiä, ei ristiriitoja",
    "criteria provided, single submitter": "yksi lähettäjä perusteluineen",
    "criteria provided, conflicting classifications": "lähettäjien luokitukset ristiriidassa",
    "no assertion criteria provided": "ei arviointiperusteita",
    "no classification provided": "ei luokitusta",
    "no classification for the single variant": "ei luokitusta yksittäiselle muutokselle",
    "no classifications from unflagged records": "ei luokitusta",
}
CPIC_PHENOTYPE = {
    "normal metabolizer": "normaali metaboloija",
    "intermediate metabolizer": "hidastunut metaboloija",
    "likely intermediate metabolizer": "todennäköisesti hidastunut metaboloija",
    "poor metabolizer": "hidas metaboloija",
    "likely poor metabolizer": "todennäköisesti hidas metaboloija",
    "rapid metabolizer": "nopea metaboloija",
    "ultrarapid metabolizer": "erittäin nopea metaboloija",
    "indeterminate": "ei määritettävissä",
    "normal function": "normaali toiminta",
    "increased function": "lisääntynyt toiminta",
    "decreased function": "heikentynyt toiminta",
    "possible decreased function": "mahdollisesti heikentynyt toiminta",
    "poor function": "heikko toiminta",
    "normal": "normaali",
    "deficient": "puutos",
    "variable": "vaihteleva",
    "uncertain susceptibility": "alttius epävarma",
    "malignant hyperthermia susceptibility": "alttius maligniin hypertermiaan",
    "no result": "ei tulosta",
}
CPIC_STRENGTH = {
    "strong": "vahva suositus",
    "moderate": "kohtalainen suositus",
    "optional": "valinnainen suositus",
    "no recommendation": "ei suositusta",
}
PGX_CATEGORY = {
    "efficacy": "teho",
    "toxicity": "haittavaikutukset",
    "dosage": "annostus",
    "metabolism/pk": "aineenvaihdunta elimistössä",
    "pd": "vaikutustapa",
    "other": "muu vaste",
}
# the same, in the form that follows "liittyy lääkkeen X ..."
PGX_CATEGORY_ILLATIVE = {
    "efficacy": "tehoon",
    "toxicity": "haittavaikutuksiin",
    "dosage": "annostukseen",
    "metabolism/pk": "aineenvaihduntaan elimistössä",
    "pd": "vaikutustapaan",
    "other": "muuhun vasteeseen",
}


def phrase(table: Dict[str, str], value: str) -> str:
    """A fixed source phrase in Finnish. Anything the table doesn't know is returned as it is."""
    value = (value or "").strip()
    known = table.get(value.lower())
    if known is not None:
        return known
    parts = [p for p in _PARTS.split(value) if p]
    if len(parts) < 2:
        return value
    return ", ".join(table.get(p.lower(), p) for p in parts)


def _pattern(term: str) -> Optional[Tuple[str, str]]:
    """(what is measured, Finnish word for the kind of measurement), or None."""
    m = _AMOUNT_OF.match(term)
    if m:
        sample = _SAMPLES.get((m.group(2) or "").lower())
        return m.group(1), "pitoisuus" + (" " + sample if sample else "")
    lower = term.lower()
    for suffix, word in _SUFFIXES:
        if lower.endswith(suffix) and len(term) > len(suffix):
            subject = term[: -len(suffix)]
            return None if _CLINICAL.search(subject) else (subject, word)
    if _LIPOPROTEIN.search(term):
        return term, "mittaus"
    return None


def load_glossary(lines: Iterable[str]) -> Glossary:
    """Lines of "english<TAB>finnish[<TAB>lab|trait]". The first line for a term wins."""
    glossary: Glossary = {}
    for line in lines:
        line = line.rstrip("\r\n")
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 2 or not fields[0].strip() or not fields[1].strip():
            continue
        term, name = fields[0].strip(), fields[1].strip()
        kind = fields[2].strip().lower() if len(fields) > 2 else ""
        if kind not in ("lab", "trait"):
            kind = "lab" if _pattern(term) else "trait"
        glossary.setdefault(term.lower(), (name, kind))
    return glossary


@lru_cache(maxsize=1)
def default_glossary() -> Glossary:
    with open(GLOSSARY_PATH, encoding="utf-8") as fh:
        return load_glossary(fh)


def trait_fi(term: str, glossary: Optional[Glossary] = None) -> Optional[str]:
    """Finnish name of one trait. An unknown measurement keeps its English name and gets
    a Finnish word for what kind of measurement it is; anything else unknown is None."""
    glossary = default_glossary() if glossary is None else glossary
    term = (term or "").strip()
    known = glossary.get(term.lower())
    if known is not None:
        return known[0]
    found = _pattern(term)
    if found is None:
        return None
    return "%s – %s" % found


def _split(category: str) -> List[str]:
    return [p.strip() for p in category.split(", ") if p.strip()]


def category_fi(category: str, glossary: Optional[Glossary] = None) -> Optional[str]:
    """A hit's category in Finnish. It may list several traits; the ones the glossary
    doesn't know stay in English. None when nothing at all could be translated."""
    glossary = default_glossary() if glossary is None else glossary
    category = (category or "").strip()
    whole = trait_fi(category, glossary) if category.lower() in glossary else None
    if whole is not None:
        return whole
    parts = _split(category)
    translated = [trait_fi(p, glossary) for p in parts]
    if not any(translated):
        return None
    return ", ".join(t or p for t, p in zip(translated, parts))


def _part_is_measurement(part: str, glossary: Glossary) -> bool:
    known = glossary.get(part.lower())
    if known is not None:
        return known[1] == "lab"
    return _pattern(part) is not None


def is_measurement(category: str, glossary: Optional[Glossary] = None) -> bool:
    """True when the category is only about amounts measured from a sample. A category
    that also names a disease or another trait is not, so that it is never filtered away
    with the measurements."""
    if glossary is None:
        return _is_measurement_default(category or "")
    category = (category or "").strip()
    if category.lower() in glossary:
        return glossary[category.lower()][1] == "lab"
    parts = _split(category)
    return bool(parts) and all(_part_is_measurement(p, glossary) for p in parts)


@lru_cache(maxsize=65536)
def _is_measurement_default(category: str) -> bool:
    return is_measurement(category, default_glossary())


def search_categories(term: str, glossary: Optional[Glossary] = None, limit: int = 40) -> List[str]:
    """English glossary terms whose Finnish name contains the search word."""
    glossary = default_glossary() if glossary is None else glossary
    needle = (term or "").strip().lower()
    if len(needle) < 2:
        return []
    found: List[str] = []
    for key, (name, _) in glossary.items():
        if needle in name.lower():
            found.append(key)
            if len(found) >= limit:
                break
    return found
