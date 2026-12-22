"""Says in Finnish what a hit means, how sure it is and how large the effect is.

Built from the stored hit when it is shown, never stored: the wording can change
without the change tracking seeing every hit as changed. A sentence never says more
than the source does: a direction or a size is given only when the source gives one.
explain_en.py says the same in English.
"""
from __future__ import annotations

import re
from decimal import Decimal
from typing import Any, Dict, List, NamedTuple, Optional

from . import terms_fi
from .terms_fi import Glossary

_DIRECTION = re.compile(r"\b(increase|decrease)\b", re.IGNORECASE)
_NUMBER = r"\d+(?:\.\d+)?(?:e-?\d+)?"
# an interval an odds ratio can have: both ends above zero
_RANGE = re.compile(r"^\[\s*(%s)\s*-\s*(%s)\s*\]" % (_NUMBER, _NUMBER), re.IGNORECASE)
_BRACKET = re.compile(r"^\s*\[.*?\]\s*")
_TAG = re.compile(r"\([^)]*\)")
_UNIT_JUNK = re.compile(r"^(?:nr\b|[\d.,\s–-])+", re.IGNORECASE)
_SD = re.compile(r"(^|[^a-z])(sd|s\.d\.?|standard deviations?)([^a-z]|$)")
_Z = re.compile(r"(^|[^a-z])z[ -]?scores?([^a-z]|$)")
_NO_UNIT = {"", "unit", "units"}

LEVEL_LABELS = {1: "hyvin pieni", 2: "pieni", 3: "kohtalainen", 4: "suuri"}
GWAS_CERTAINTY = {1: "merkitsevä", 2: "vahva", 3: "hyvin vahva"}
PGX_CERTAINTY = {
    "1A": "vahva näyttö", "1B": "vahva näyttö", "2A": "kohtalainen näyttö", "2B": "kohtalainen näyttö",
    "3": "heikko näyttö", "4": "ei tukevaa näyttöä",
}
PGX_HELP = {
    "3": " Perustuu yksittäiseen tutkimukseen, tai tutkimusten tulokset ovat ristiriitaisia.",
    "4": " Tutkimukset eivät tue yhteyttä.",
}


class Effect(NamedTuple):
    kind: Optional[str]       # "or", "beta", "z" (a test statistic), or None when the source doesn't say
    value: Optional[float]
    direction: Optional[str]  # "up", "down" or None
    unit: str


_UNKNOWN = Effect(None, None, None, "")


def parse_effect(effect: str, ci: str) -> Effect:
    """Reads the GWAS Catalog's "OR or BETA" value.

    The catalog marks a beta by writing "increase" or "decrease" after the confidence
    interval. A value is taken for an odds ratio only when it comes with a numeric
    interval above zero and nothing else: without one the catalog does not say what the
    number is, and a wrong guess would put a made-up risk in front of the reader.
    """
    try:
        value = float((effect or "").strip())
    except ValueError:
        return _UNKNOWN
    if value != value or value in (float("inf"), float("-inf")):
        return _UNKNOWN
    ci = (ci or "").strip()
    m = _DIRECTION.search(ci)
    if m:
        if value < 0:  # the catalog gives betas unsigned; a signed one contradicts its own direction word
            return Effect(None, value, None, "")
        unit = _UNIT_JUNK.sub("", _BRACKET.sub("", ci[: m.start()])).strip()
        direction = "up" if m.group(1).lower() == "increase" else "down"
        if _Z.search(unit.lower()):
            return Effect("z", value, direction, "")
        return Effect("beta", value, direction, unit)
    if value <= 0:
        return _UNKNOWN
    interval = _RANGE.match(ci)
    rest = _TAG.sub("", ci[interval.end():] if interval else ci).strip()
    if interval is None or rest or float(interval.group(1)) <= 0 or float(interval.group(2)) <= 0:
        return Effect(None, value, None, "")
    return Effect("or", value, "up" if value > 1 else ("down" if value < 1 else None), "")


def _num(value: float) -> str:
    text = format(value, ".3g")
    if "e" in text:
        text = format(Decimal(text), "f")
    return text.replace(".", ",")


def _copies(copies: Any, allele: str) -> str:
    what = "alleelista " + allele if allele else "tutkimuksen vaikutusalleelista"
    if copies == 1:
        return "Sinulla on yksi kopio %s." % what
    if copies == 2:
        return "Sinulla on kaksi kopiota %s." % what
    return "Sinulla on tutkimuksen vaikutusalleeli%s." % (" " + allele if allele else "")


def _grade(distance: float, cuts: List[float]) -> int:
    for level, cut in enumerate(cuts, 1):
        if distance < cut:
            return level
    return len(cuts) + 1


# Words a study adds to its trait's name that say how it was recorded, not what it is.
_BOOKKEEPING = {
    "phecode", "mtag", "ukb", "ukbb", "finngen", "data", "field", "icd", "icd10", "self", "reported",
    "level", "measurement", "trait", "the", "a", "an", "of", "in", "for", "to", "and", "is", "your", "what",
}
_TRANSFORM = re.compile(r"\b(?:inv(?:erse)?|rank)[ -]normal(?:ized|ised)?(?: transform(?:ed|ation))?\b", re.IGNORECASE)
_SAME_WORD = {"carcinoma": "cancer", "colour": "color", "behaviour": "behavior", "disorder": "disease"}


def _words(text: str) -> set:
    """The words that carry a trait name's meaning, for comparing two names."""
    words = set()
    for word in re.findall(r"[a-z0-9äöå]+", _TRANSFORM.sub(" ", text.lower())):
        if len(word) > 3 and word.endswith("s") and not word.endswith("ss"):
            word = word[:-1]
        word = _SAME_WORD.get(word, word)
        if not word.isdigit() and word not in _BOOKKEEPING:
            words.add(word)
    return words


def _studied(hit: Dict[str, Any], category: str, title_fi: Optional[str]) -> str:
    """What the study measured, for the sentence. The category is the catalog's topic for
    the study, and the reported name can be narrower: a study filed under "hepatitis C"
    may be about the response to its treatment. So the Finnish topic stands in for the
    reported name only when that name adds nothing to it."""
    reported = (hit.get("title") or "").strip()
    topic = title_fi or category
    if not reported or _words(reported) <= _words(category) | _words(title_fi or ""):
        return "«%s»" % (topic or reported)
    if not topic:
        return "«%s»" % reported
    return "«%s» (aihepiiri: %s)" % (reported, topic)


def _gwas(hit: Dict[str, Any], detail: Dict[str, Any], glossary: Glossary) -> Dict[str, Any]:
    category = (hit.get("category") or "").strip()
    title_fi = terms_fi.category_fi(category, glossary)
    trait = _studied(hit, category, title_fi)
    effect = parse_effect(str(detail.get("effect") or ""), str(detail.get("ci") or ""))
    parts = [_copies(hit.get("copies"), str(detail.get("risk_allele") or "").strip())]
    result: Dict[str, Any] = {"level": None, "label": "ei tiedossa", "direction": effect.direction,
                              "help": "Lähde ei kerro vaikutuksen suuruutta."}
    value = effect.value or 0.0

    if effect.kind == "or" and effect.direction is not None:
        ratio = max(value, 1.0 / value)
        percent = round(abs(value - 1) * 100)
        change = "alle 1 %" if percent < 1 else "%d %%" % percent
        if effect.direction == "up":
            side, word = "suurempaan", "suurempi"
            big = "%s-kertainen todennäköisyys" % _num(value)
        else:
            side, word = "pienempään", "pienempi"
            big = "%s %s todennäköisyys" % (change, word)
        # a vetosuhde overstates the change in probability, the more so the larger it is
        rough = "enintään noin %s" % big if ratio >= 1.5 else "karkeasti %s %s" % (change, word)
        parts.append(
            "Tutkimuksessa tämä alleeli liittyi %s todennäköisyyteen ominaisuudelle %s: "
            "vetosuhde %s kopiota kohden, %s." % (side, trait, _num(value), rough)
        )
        level = _grade(ratio, [1.1, 1.5, 3.0])
        result.update(level=level, label=LEVEL_LABELS[level],
                      help="Vetosuhde %s yhtä alleelin kopiota kohden." % _num(value))
    elif effect.kind == "or":
        parts.append("Tutkimuksessa tämä alleeli liittyi ominaisuuteen %s, mutta vetosuhde on noin 1, "
                     "eli eroa ei käytännössä näkynyt." % trait)
        result.update(level=1, label=LEVEL_LABELS[1], help="Vetosuhde noin 1.")
    elif effect.kind == "beta":
        unit = effect.unit.strip()
        lower = unit.lower()
        # "% SD" is a hundredth of a deviation, not a deviation
        standardised = bool(_SD.search(lower)) and "%" not in lower and "percent" not in lower
        unknown_unit = lower in _NO_UNIT
        if standardised:
            shown = "keskihajontaa"
        elif unknown_unit:
            shown = "yksikköä (lähde ei kerro yksikköä)"
        else:
            shown = unit
        side = "suurempaan" if effect.direction == "up" else "pienempään"
        # without a unit the number may be a measured value or, for a disease, a change in odds
        what = "arvoon tai todennäköisyyteen" if unknown_unit else "arvoon"
        parts.append(
            "Tutkimuksessa tämä alleeli liittyi %s %s ominaisuudessa %s: muutos %s %s kopiota kohden."
            % (side, what, trait, _num(value), shown)
        )
        if standardised:
            level = _grade(value, [0.05, 0.2, 0.5])
            result.update(level=level, label=LEVEL_LABELS[level],
                          help="Muutos %s keskihajontaa yhtä alleelin kopiota kohden." % _num(value))
        else:
            result.update(label="ei luokiteltavissa", help=(
                "Muutos %s %s yhtä alleelin kopiota kohden. Yksikkö vaihtelee tutkimuksittain, "
                "joten suuruutta ei voi verrata muihin osumiin." % (_num(value), shown)))
    elif effect.kind == "z":
        side = "suurempaan" if effect.direction == "up" else "pienempään"
        note = ("Lähde antaa vain z-arvon %s. Se on testisuure, joka kuvaa yhteyden varmuutta, "
                "ei vaikutuksen suuruutta." % _num(value))
        parts.append("Tutkimuksessa tämä alleeli liittyi %s arvoon tai todennäköisyyteen ominaisuudessa %s. %s"
                     % (side, trait, note))
        result["help"] = note
    else:
        tail = "Lähde ei kerro vaikutuksen suuntaa eikä suuruutta."
        if effect.value is not None:
            if effect.value > 1 and not str(detail.get("ci") or "").strip().strip("[]()NRnr "):
                tail = ("Lähde antaa vaikutukselle arvon %s ilman luottamusväliä. Se on todennäköisesti vetosuhde, "
                        "mutta lähde ei kerro, mitä se mittaa." % _num(effect.value))
            else:
                tail = "Lähde antaa vaikutukselle arvon %s mutta ei kerro, mitä se mittaa." % _num(effect.value)
            result["help"] = tail
        parts.append("Tutkimuksessa tämä alleeli liittyi ominaisuuteen %s. %s" % (trait, tail))

    evidence = hit.get("evidence")
    certainty = {
        "label": GWAS_CERTAINTY.get(evidence if isinstance(evidence, int) else 0, "merkitsevä"),
        "help": "%s. Mitä pienempi p-arvo, sitä epätodennäköisempää on, että yhteys on sattumaa. "
                "Se ei kerro, kuinka suuri vaikutus on." % (hit.get("evidence_label") or "p-arvo ei tiedossa"),
    }
    return {"title_fi": title_fi, "sentence": " ".join(parts), "certainty": certainty, "effect": result}


def _conditions(raw: str, glossary: Glossary) -> Optional[str]:
    """Condition names in Finnish where the glossary knows them; None if it knows none."""
    names = [p.strip() for p in re.split(r"[;|]", raw or "") if p.strip()]
    translated = [(glossary.get(n.lower()) or (None, ""))[0] for n in names]
    if not any(translated):
        return None
    return "; ".join(t or n for t, n in zip(translated, names))


def _clinvar(hit: Dict[str, Any], detail: Dict[str, Any], glossary: Glossary) -> Dict[str, Any]:
    tracked = detail.get("tracked") or {}
    phenotypes = str(tracked.get("phenotypes") or "").strip()
    title_fi = _conditions(phenotypes, glossary)
    parts = ["ClinVarin luokitus tälle muutokselle: %s." % terms_fi.phrase(
        terms_fi.SIGNIFICANCE, str(tracked.get("significance") or "ei tiedossa"))]
    if title_fi:  # an untranslated name is already the card's title
        parts.append("Siihen liitetty tila: %s." % title_fi)
    copies, category = hit.get("copies"), hit.get("category")
    count = {1: "Sinulla on yksi kopio.", 2: "Sinulla on kaksi kopiota."}.get(copies, "")
    if category == "patogeeninen":
        if copies == 1:
            parts.append(count + " Jos tila periytyy peittyvästi, yksi kopio tarkoittaa kantajuutta, ei sairautta.")
        elif count:
            parts.append(count + " Katso tarkastustaso ennen kuin teet johtopäätöksiä.")
    elif category == "lääkevaste":
        parts.append("Luokitus tarkoittaa, että muutos voi vaikuttaa lääkkeen tehoon tai haittoihin. Se ei ole sairaus.")
    elif category == "riskitekijä":
        parts.append((count + " " if count else "") + "Riskitekijä lisää todennäköisyyttä mutta ei yksin aiheuta tilaa.")
    stars = hit.get("evidence")
    certainty = {
        "label": terms_fi.phrase(terms_fi.REVIEW_STATUS, str(tracked.get("review_status") or "ei tiedossa")),
        "help": "ClinVarin tarkastustaso %s/4. Se kertoo, kuinka hyvin luokitus on tarkistettu, "
                "ei sitä, kuinka vakava muutos on." % (stars if isinstance(stars, int) else "?"),
    }
    return {"title_fi": title_fi, "sentence": " ".join(parts), "certainty": certainty, "effect": None}


def _pgx(hit: Dict[str, Any], detail: Dict[str, Any], glossary: Glossary) -> Dict[str, Any]:
    kinds = [k.strip() for k in str(hit.get("category") or "").split(";") if k.strip()]
    about = " ja ".join(terms_fi.PGX_CATEGORY_ILLATIVE.get(k.lower(), k) for k in kinds) or "vasteeseen"
    where = " kohdassa %s" % hit["rsid"] if hit.get("rsid") else ""
    level = str((detail.get("tracked") or {}).get("level") or "").strip().upper()
    if level == "4":  # ClinPGx's level for annotations the evidence does not support
        parts = ["Genotyyppisi %s%s yhteyttä lääkkeen %s %s on tutkittu, mutta näyttö ei tue yhteyttä." % (
            hit.get("genotype") or "", where, hit.get("title") or "", about)]
    else:
        parts = ["Genotyyppisi %s%s on tutkimuksissa liitetty lääkkeen %s %s." % (
            hit.get("genotype") or "", where, hit.get("title") or "", about)]
    phenotypes = str(detail.get("phenotypes") or "").strip()
    if phenotypes:
        parts.append("Tulos koskee potilaita, joilla on: %s. Se ei kerro, onko sinulla kyseinen tila." % (
            _conditions(phenotypes, glossary) or phenotypes))
    parts.append("Tarkempi kuvaus on alla englanniksi.")
    certainty = {
        "label": PGX_CERTAINTY.get(level, "näyttötaso ei tiedossa"),
        "help": "ClinPGx:n näyttötaso %s (asteikko 1A vahvin, 4 heikoin).%s" % (level or "?", PGX_HELP.get(level, "")),
    }
    return {"title_fi": None, "sentence": " ".join(parts), "certainty": certainty, "effect": None}


def _cpic(hit: Dict[str, Any], detail: Dict[str, Any]) -> Dict[str, Any]:
    tracked = detail.get("tracked") or {}
    phenotype = tracked.get("phenotype")
    if isinstance(phenotype, dict):
        genes = "; ".join(
            "%s: %s" % (gene, terms_fi.phrase(terms_fi.CPIC_PHENOTYPE, value) if value else "ei tiedossa")
            for gene, value in sorted(phenotype.items())
        )
    else:
        genes = str(phenotype or "ei tiedossa")
    actionable = detail.get("actionable")
    if actionable is True:
        verdict = "Tulos poikkeaa tavanomaisesta."
    elif actionable is False:
        verdict = "Tulos on tavanomainen."
    else:
        verdict = "CPIC ei anna tälle tulokselle tulkintaa."
    sentence = (
        "Geenituloksesi: %s. %s CPIC:n suositus lääkkeelle %s tälle tulokselle on alla englanniksi. "
        "Se on tarkoitettu hoitavalle lääkärille." % (genes, verdict, hit.get("title") or "")
    )
    certainty = {
        "label": terms_fi.phrase(terms_fi.CPIC_STRENGTH, str(tracked.get("classification") or "ei tiedossa")),
        "help": "CPIC:n oma arvio suosituksen vahvuudesta.",
    }
    return {"title_fi": None, "sentence": sentence, "certainty": certainty, "effect": None}


def explain(hit: Dict[str, Any], glossary: Optional[Glossary] = None, lang: str = "fi") -> Dict[str, Any]:
    if lang == "en":
        from . import explain_en  # it builds on this module

        return explain_en.explain(hit)
    glossary = terms_fi.default_glossary() if glossary is None else glossary
    detail = hit.get("detail") or {}
    source = hit.get("source")
    if source == "gwas":
        return _gwas(hit, detail, glossary)
    if source == "clinvar":
        return _clinvar(hit, detail, glossary)
    if source == "pgx":
        return _pgx(hit, detail, glossary)
    if source == "cpic":
        return _cpic(hit, detail)
    return {"title_fi": None, "sentence": "", "certainty": None, "effect": None}
