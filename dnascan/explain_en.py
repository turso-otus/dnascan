"""The same explanations as explain.py, in English.

The rules are the ones explain.py states: a sentence never says more than the source
does, and a direction or a size is given only when the source gives one. The sources'
own names and phrases are already English, so nothing here needs the glossary.
"""
from __future__ import annotations

from decimal import Decimal
from typing import Any, Dict

from .explain import _NO_UNIT, _SD, _grade, _words, parse_effect

LEVEL_LABELS = {1: "very small", 2: "small", 3: "moderate", 4: "large"}
GWAS_CERTAINTY = {1: "significant", 2: "strong", 3: "very strong"}
PGX_CERTAINTY = {
    "1A": "strong evidence", "1B": "strong evidence", "2A": "moderate evidence", "2B": "moderate evidence",
    "3": "weak evidence", "4": "no supporting evidence",
}
PGX_HELP = {
    "3": " Based on a single study, or the studies disagree.",
    "4": " The studies do not support the association.",
}
# what a ClinPGx annotation is about, in the form that follows "linked to the ... of the drug X"
PGX_ABOUT = {
    "efficacy": "efficacy", "toxicity": "side effects", "dosage": "dosage",
    "metabolism/pk": "metabolism", "pd": "mechanism of action", "other": "other response",
}
CPIC_STRENGTH = {
    "strong": "strong recommendation", "moderate": "moderate recommendation",
    "optional": "optional recommendation", "no recommendation": "no recommendation",
}


def _num(value: float) -> str:
    text = format(value, ".3g")
    if "e" in text:
        text = format(Decimal(text), "f")
    return text


def _copies(copies: Any, allele: str) -> str:
    what = "allele " + allele if allele else "the study's effect allele"
    if copies == 1:
        return "You have one copy of %s." % what
    if copies == 2:
        return "You have two copies of %s." % what
    return "You have the study's effect allele%s." % (" " + allele if allele else "")


def _studied(hit: Dict[str, Any], category: str) -> str:
    """What the study measured. The reported name can be narrower than the catalog's topic
    for the study, so the topic is added whenever the name says something the topic doesn't."""
    reported = (hit.get("title") or "").strip()
    if not reported:
        return "«%s»" % category
    if not category or _words(reported) <= _words(category):
        return "«%s»" % reported
    return "«%s» (topic: %s)" % (reported, category)


def _gwas(hit: Dict[str, Any], detail: Dict[str, Any]) -> Dict[str, Any]:
    category = (hit.get("category") or "").strip()
    trait = _studied(hit, category)
    effect = parse_effect(str(detail.get("effect") or ""), str(detail.get("ci") or ""))
    parts = [_copies(hit.get("copies"), str(detail.get("risk_allele") or "").strip())]
    result: Dict[str, Any] = {"level": None, "label": "unknown", "direction": effect.direction,
                              "help": "The source does not give the size of the effect."}
    value = effect.value or 0.0

    if effect.kind == "or" and effect.direction is not None:
        ratio = max(value, 1.0 / value)
        percent = round(abs(value - 1) * 100)
        change = "less than 1%" if percent < 1 else "%d%%" % percent
        if effect.direction == "up":
            word = "higher"
            big = "%s times the likelihood" % _num(value)
        else:
            word = "lower"
            big = "a %s lower likelihood" % change
        # an odds ratio overstates the change in probability, the more so the larger it is
        rough = "at most about %s" % big if ratio >= 1.5 else "roughly %s %s" % (change, word)
        parts.append(
            "In the study this allele was associated with a %s likelihood of %s: "
            "odds ratio %s per copy, %s." % (word, trait, _num(value), rough)
        )
        level = _grade(ratio, [1.1, 1.5, 3.0])
        result.update(level=level, label=LEVEL_LABELS[level],
                      help="Odds ratio %s per copy of the allele." % _num(value))
    elif effect.kind == "or":
        parts.append("In the study this allele was associated with %s, but the odds ratio is about 1, "
                     "so there was practically no difference." % trait)
        result.update(level=1, label=LEVEL_LABELS[1], help="Odds ratio about 1.")
    elif effect.kind == "beta":
        unit = effect.unit.strip()
        lower = unit.lower()
        # "% SD" is a hundredth of a deviation, not a deviation
        standardised = bool(_SD.search(lower)) and "%" not in lower and "percent" not in lower
        unknown_unit = lower in _NO_UNIT
        if standardised:
            shown = "standard deviations"
        elif unknown_unit:
            shown = "units (the source does not give the unit)"
        else:
            shown = unit
        word = "higher" if effect.direction == "up" else "lower"
        # without a unit the number may be a measured value or, for a disease, a change in odds
        what = "value or likelihood" if unknown_unit else "value"
        parts.append(
            "In the study this allele was associated with a %s %s for %s: a change of %s %s per copy."
            % (word, what, trait, _num(value), shown)
        )
        if standardised:
            level = _grade(value, [0.05, 0.2, 0.5])
            result.update(level=level, label=LEVEL_LABELS[level],
                          help="A change of %s standard deviations per copy of the allele." % _num(value))
        else:
            result.update(label="cannot be graded", help=(
                "A change of %s %s per copy of the allele. The unit differs from study to study, "
                "so the size cannot be compared with other hits." % (_num(value), shown)))
    elif effect.kind == "z":
        word = "higher" if effect.direction == "up" else "lower"
        note = ("The source gives only a z-score of %s. It is a test statistic that describes how certain "
                "the association is, not how large the effect is." % _num(value))
        parts.append("In the study this allele was associated with a %s value or likelihood for %s. %s"
                     % (word, trait, note))
        result["help"] = note
    else:
        tail = "The source gives neither the direction nor the size of the effect."
        if effect.value is not None:
            if effect.value > 1 and not str(detail.get("ci") or "").strip().strip("[]()NRnr "):
                tail = ("The source gives the effect a value of %s without a confidence interval. It is probably "
                        "an odds ratio, but the source does not say what it measures." % _num(effect.value))
            else:
                tail = "The source gives the effect a value of %s but does not say what it measures." % _num(effect.value)
            result["help"] = tail
        parts.append("In the study this allele was associated with %s. %s" % (trait, tail))

    evidence = hit.get("evidence")
    certainty = {
        "label": GWAS_CERTAINTY.get(evidence if isinstance(evidence, int) else 0, "significant"),
        "help": "%s. The smaller the p-value, the less likely it is that the association is chance. "
                "It does not say how large the effect is." % (hit.get("evidence_label") or "p-value unknown"),
    }
    return {"title_fi": None, "sentence": " ".join(parts), "certainty": certainty, "effect": result}


def _clinvar(hit: Dict[str, Any], detail: Dict[str, Any]) -> Dict[str, Any]:
    tracked = detail.get("tracked") or {}
    parts = ["ClinVar's classification for this variant: %s." % (
        str(tracked.get("significance") or "").strip() or "unknown")]
    copies, category = hit.get("copies"), hit.get("category")
    count = {1: "You have one copy.", 2: "You have two copies."}.get(copies, "")
    # the category is the key the matcher stores, whatever the language of the page
    if category == "patogeeninen":
        if copies == 1:
            parts.append(count + " If the condition is inherited recessively, one copy means you are a carrier; "
                                 "it does not mean you have the condition.")
        elif count:
            parts.append(count + " Look at the review status before drawing conclusions.")
    elif category == "lääkevaste":
        parts.append("The classification means the variant may affect how well a drug works or its "
                     "side effects. It is not a disease.")
    elif category == "riskitekijä":
        parts.append((count + " " if count else "") + "A risk factor raises the likelihood but does not "
                                                      "cause the condition on its own.")
    stars = hit.get("evidence")
    certainty = {
        "label": str(tracked.get("review_status") or "").strip() or "unknown",
        "help": "ClinVar review status %s/4. It says how well the classification has been reviewed, "
                "not how serious the variant is." % (stars if isinstance(stars, int) else "?"),
    }
    return {"title_fi": None, "sentence": " ".join(parts), "certainty": certainty, "effect": None}


def _pgx(hit: Dict[str, Any], detail: Dict[str, Any]) -> Dict[str, Any]:
    kinds = [k.strip() for k in str(hit.get("category") or "").split(";") if k.strip()]
    about = " and ".join(PGX_ABOUT.get(k.lower(), k) for k in kinds) or "response"
    where = " at %s" % hit["rsid"] if hit.get("rsid") else ""
    level = str((detail.get("tracked") or {}).get("level") or "").strip().upper()
    if level == "4":  # ClinPGx's level for annotations the evidence does not support
        parts = ["A link between your genotype %s%s and the %s of the drug %s has been studied, "
                 "but the evidence does not support it." % (
                     hit.get("genotype") or "", where, about, hit.get("title") or "")]
    else:
        parts = ["In studies your genotype %s%s has been linked to the %s of the drug %s." % (
            hit.get("genotype") or "", where, about, hit.get("title") or "")]
    phenotypes = str(detail.get("phenotypes") or "").strip()
    if phenotypes:
        parts.append("The finding is about patients who have: %s. It does not say whether you have "
                     "the condition." % phenotypes)
    parts.append("A fuller description is below.")
    certainty = {
        "label": PGX_CERTAINTY.get(level, "evidence level unknown"),
        "help": "ClinPGx evidence level %s (1A is the strongest, 4 the weakest).%s" % (
            level or "?", PGX_HELP.get(level, "")),
    }
    return {"title_fi": None, "sentence": " ".join(parts), "certainty": certainty, "effect": None}


def _cpic(hit: Dict[str, Any], detail: Dict[str, Any]) -> Dict[str, Any]:
    tracked = detail.get("tracked") or {}
    phenotype = tracked.get("phenotype")
    if isinstance(phenotype, dict):
        genes = "; ".join("%s: %s" % (gene, value or "unknown") for gene, value in sorted(phenotype.items()))
    else:
        genes = str(phenotype or "unknown")
    actionable = detail.get("actionable")
    if actionable is True:
        verdict = "The result differs from the usual one."
    elif actionable is False:
        verdict = "The result is the usual one."
    else:
        verdict = "CPIC gives no interpretation for this result."
    sentence = (
        "Your gene result: %s. %s CPIC's recommendation for the drug %s with this result is below. "
        "It is written for the treating doctor." % (genes, verdict, hit.get("title") or "")
    )
    classification = str(tracked.get("classification") or "").strip()
    certainty = {
        "label": CPIC_STRENGTH.get(classification.lower(), classification or "unknown"),
        "help": "CPIC's own rating of how strong the recommendation is.",
    }
    return {"title_fi": None, "sentence": sentence, "certainty": certainty, "effect": None}


def explain(hit: Dict[str, Any]) -> Dict[str, Any]:
    detail = hit.get("detail") or {}
    source = hit.get("source")
    if source == "gwas":
        return _gwas(hit, detail)
    if source == "clinvar":
        return _clinvar(hit, detail)
    if source == "pgx":
        return _pgx(hit, detail)
    if source == "cpic":
        return _cpic(hit, detail)
    return {"title_fi": None, "sentence": "", "certainty": None, "effect": None}
