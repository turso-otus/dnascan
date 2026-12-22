"""English for the Finnish texts the app stores or sends.

The matchers and the updater write their notes and error messages in Finnish, and
some of them are stored in the database. They are translated here when they are shown,
so choosing a language never changes what is stored and never looks like a changed hit.
A text this module does not know is returned as it is.
"""
from __future__ import annotations

import re
from typing import Any, Callable, Dict, List, Pattern, Tuple, Union

from . import match_cpic as cpic
from .parser import NOT_23ANDME

LANGUAGES = ("fi", "en")
DEFAULT = "fi"


def pick(value: Any) -> str:
    """The language a request asks for; anything unknown is the default."""
    return value if value in LANGUAGES else DEFAULT


FIXED: Dict[str, str] = {
    # gene coverage notes (match_cpic)
    cpic.NOTE_STRUCTURAL: "A deleted or duplicated gene cannot be seen in chip data.",
    cpic.NOTE_NO_PHENOTYPE: "CPIC gives no phenotype for this result.",
    cpic.NOTE_NOT_ON_CHIP: "None of the gene's defining positions are in the raw data.",
    cpic.NOTE_NO_MARKERS: "The gene cannot be worked out from single markers.",
    cpic.NOTE_UNEXPLAINED: "The observed combination matches no allele pair defined by CPIC.",
    cpic.NOTE_ASSUMES_HIDDEN: "The result assumes variants at positions the chip does not measure.",
    cpic.NOTE_TOO_MANY: "There are too many possible interpretations to list.",
    cpic.NOTE_PRESUMED: (
        "No variants were seen at the measured positions, but not everything could be checked. "
        "The result is an assumption, not a confirmed normal."
    ),
    cpic.NOTE_OTHER_EXPLANATIONS: "The same data also fits other allele pairs.",
    cpic.NOTE_MIXED_PLOIDY: (
        "Some positions have one copy and some have two, so the result cannot be interpreted."
    ),
    # server
    "Pyyntö hylätty": "Request refused",
    "Ei löydy": "Not found",
    "Päivitys on käynnissä. Merkitse osumat nähdyiksi, kun se on valmis.":
        "An update is running. Mark the hits as seen when it has finished.",
    "Päivitys on käynnissä. Odota, että se valmistuu.": "An update is running. Wait for it to finish.",
    "Tiedoston koko puuttuu pyynnöstä": "The request does not give the size of the file",
    "Tiedosto on liian suuri ollakseen 23andMe-raakadataa": "The file is too large to be 23andMe raw data",
    "Valitse ensin raakadatatiedosto.": "Choose a raw data file first.",
    "Päivitys on jo käynnissä.": "An update is already running.",
    NOT_23ANDME: "The file does not look like 23andMe raw data",
    # updater
    "Ladattu tiedosto on vioittunut. Yritä päivitystä uudelleen.":
        "The downloaded file is corrupt. Try the update again.",
    "GWAS Catalog: paketissa ei ole TSV-tiedostoa": "GWAS Catalog: the archive has no TSV file",
    # sources
    "Julkinen (NCBI)": "Public domain (NCBI)",
}

_Rule = Tuple[Pattern[str], Union[str, Callable[["re.Match[str]"], str]]]


def _not_excluded(m: "re.Match[str]") -> str:
    names = re.sub(r" ja (\d+) muuta$", r" and \1 more", m.group(1))
    if m.group(2) == "Sen":
        return "Not excluded: %s. Its defining positions could not be checked." % names
    return "Not excluded: %s. Their defining positions could not be checked." % names


PATTERNS: List[_Rule] = [
    (re.compile(r"^Ei poissuljettu: (.*)\. (Sen|Niiden) määrittäviä kohtia ei voitu tarkistaa\.$", re.S),
     _not_excluded),
    (re.compile(r"^(\d+)/4 tähteä$"), r"\1/4 stars"),
    (re.compile(r"^Taso (.*)$"), r"Level \1"),
    (re.compile(r"^(.+): (?:lähde|annotaatio|genotyyppi)tiedostossa ei ole yhtään luettavaa riviä$"),
     r"\1: the source file has no readable rows"),
    (re.compile(r"^(.+): lähdetiedoston muoto on muuttunut \(puuttuu: (.*)\)$"),
     r"\1: the format of the source file has changed (missing: \2)"),
    (re.compile(r"^CPIC: taulu (.+) on tyhjä$"), r"CPIC: the table \1 is empty"),
    (re.compile(r"^CPIC: taulu (.+) ei ole kelvollista JSONia$"), r"CPIC: the table \1 is not valid JSON"),
    (re.compile(r"^Lataus epäonnistui: lataus jäi kesken \((\d+) / (\d+) tavua\)$"),
     r"The download failed: it was cut short (\1 / \2 bytes)"),
    (re.compile(r"^Lataus epäonnistui: (.*)$", re.S), r"The download failed: \1"),
    (re.compile(r"^Odottamaton virhe: (.*)$", re.S), r"Unexpected error: \1"),
]


def text(message: Any) -> Any:
    """One of the app's own Finnish texts in English. Text from a source is not touched."""
    if not isinstance(message, str):
        return message
    known = FIXED.get(message)
    if known is not None:
        return known
    for pattern, replacement in PATTERNS:
        if pattern.match(message):
            return pattern.sub(replacement, message, count=1)
    return message


def gene_call(call: Dict[str, Any]) -> Dict[str, Any]:
    """A copy of a stored gene call with its notes in English. The status stays as the
    stored key: the page has its own name for each."""
    out = dict(call)
    out["notes"] = [text(note) for note in call.get("notes") or []]
    return out
