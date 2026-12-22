"""The public research databases and how to fetch them.

Every download is a fixed URL for a whole public file. Nothing derived from the
user's DNA is ever put into a request.
"""
from __future__ import annotations

import os
import urllib.request
from dataclasses import dataclass
from email.utils import parsedate_to_datetime
from typing import Callable, Dict, Tuple

CHUNK = 1 << 16
TIMEOUT = 60
USER_AGENT = "dnascan"

_CPIC = "https://api.cpicpgx.org/v1/"


@dataclass(frozen=True)
class Remote:
    name: str  # local file name
    url: str


@dataclass(frozen=True)
class Source:
    key: str
    label: str
    homepage: str
    license: str
    files: Tuple[Remote, ...]


SOURCES: Dict[str, Source] = {
    "clinvar": Source(
        "clinvar", "ClinVar", "https://www.ncbi.nlm.nih.gov/clinvar/", "Julkinen (NCBI)",
        (Remote(
            "variant_summary.txt.gz",
            "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",
        ),),
    ),
    "gwas": Source(
        "gwas", "GWAS Catalog", "https://www.ebi.ac.uk/gwas/", "CC0 (EMBL-EBI / NHGRI)",
        (Remote(
            "gwas-associations.zip",
            "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
            "gwas-catalog-associations_ontology-annotated-full.zip",
        ),),
    ),
    "cpic": Source(
        "cpic", "CPIC", "https://cpicpgx.org/", "CC0 (CPIC)",
        tuple(
            Remote(table + ".json", _CPIC + query)
            for table, query in (
                ("change_log", "change_log?select=date&order=date.desc&limit=1"),
                ("allele_definition", "allele_definition"),
                ("allele_location_value", "allele_location_value"),
                ("sequence_location", "sequence_location"),
                ("recommendation", "recommendation"),
                ("drug", "drug?select=drugid,name"),
                ("guideline", "guideline?select=id,name,url"),
                (
                    "diplotype",
                    "diplotype?select=genesymbol,diplotype,generesult,totalactivityscore,"
                    "ehrpriority,lookupkey",
                ),
            )
        ),
    ),
    "pgx": Source(
        "pgx", "ClinPGx", "https://www.clinpgx.org/", "CC BY-SA 4.0 (ClinPGx / PharmGKB)",
        (Remote(
            "clinicalAnnotations.zip",
            "https://api.clinpgx.org/v1/download/file/data/clinicalAnnotations.zip",
        ),),
    ),
}


def _version(last_modified: str) -> str:
    if not last_modified:
        return ""
    try:
        return parsedate_to_datetime(last_modified).strftime("%Y-%m-%d")
    except (TypeError, ValueError):
        return last_modified


def download(
    remote: Remote,
    dest_dir: str,
    progress: Callable[[int, int], None],
    opener: Callable = urllib.request.urlopen,
) -> Tuple[str, str]:
    """Fetch one file. Returns (path, version). The old file survives any failure."""
    os.makedirs(dest_dir, exist_ok=True)
    path = os.path.join(dest_dir, remote.name)
    version_path = path + ".version"
    part = path + ".part"
    request = urllib.request.Request(remote.url, headers={"User-Agent": USER_AGENT})
    with opener(request, timeout=TIMEOUT) as response:
        version = _version(response.headers.get("Last-Modified") or "")
        if version and os.path.exists(path) and os.path.exists(version_path):
            with open(version_path, encoding="utf-8") as fh:
                if fh.read().strip() == version:
                    return path, version  # same file as last time; don't fetch the body
        total = int(response.headers.get("Content-Length") or 0)
        done = 0
        try:
            with open(part, "wb") as out:
                while True:
                    chunk = response.read(CHUNK)
                    if not chunk:
                        break
                    out.write(chunk)
                    done += len(chunk)
                    progress(done, total)
            if total and done != total:
                raise OSError("lataus jäi kesken (%d / %d tavua)" % (done, total))
            os.replace(part, path)
        finally:
            if os.path.exists(part):
                os.remove(part)
    with open(version_path, "w", encoding="utf-8") as fh:
        fh.write(version)
    return path, version
