"""Test helpers: small but correctly shaped source files, and a fake network."""
from __future__ import annotations

import gzip
import io
import json
import urllib.error
import zipfile
from typing import Dict, Optional

import test_match_clinvar as cv
import test_match_cpic as cp
import test_match_gwas as gw
import test_match_pgx as px
from dnascan.parser import Genotype
from dnascan.sources import SOURCES

GENOTYPES = [
    Genotype("rs111", "1", 100, "AG"),   # ClinVar fixture variant
    Genotype("rs1", "1", 10, "CT"),      # GWAS and ClinPGx fixture SNP
    Genotype("rs10", "2", 100, "GG"),    # CPIC fixture: GENEA *2/*2
    Genotype("rs20", "2", 200, "CC"),
]


def gz(text: str) -> bytes:
    return gzip.compress(text.encode("utf-8"))


def zipped(files: Dict[str, str]) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        for name, text in files.items():
            z.writestr(name, text)
    return buf.getvalue()


def clinvar_payload(*rows: str) -> bytes:
    return gz(cv.HEADER + "".join(rows or (cv.row(),)))


def gwas_payload(*rows: str, header: str = gw.HEADER) -> bytes:
    return zipped({"gwas-catalog-download-associations-alt-full.tsv": header + "".join(rows or (gw.row(),))})


def pgx_payload() -> bytes:
    return zipped(
        {
            "CREATED_2025-07-05.txt": "",
            "clinical_annotations.tsv": px.ANN_HEADER + px.ann(),
            "clinical_ann_alleles.tsv": px.ALLELE_HEADER + px.allele(gt="CT"),
        }
    )


class FakeResponse:
    def __init__(self, body: bytes, headers: Dict[str, str], fail_after: Optional[int] = None):
        self._buf = io.BytesIO(body)
        self.headers = dict(headers)
        self.headers.setdefault("Content-Length", str(len(body)))
        self.bytes_read = 0
        self._fail_after = fail_after

    def read(self, n: int = -1) -> bytes:
        if self._fail_after is not None and self.bytes_read >= self._fail_after:
            raise ConnectionResetError("connection lost")
        chunk = self._buf.read(1 if self._fail_after is not None else n)
        self.bytes_read += len(chunk)
        return chunk

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class FakeNet:
    """Stands in for urllib.request.urlopen. Maps URL -> body."""

    def __init__(self):
        self.bodies: Dict[str, bytes] = {}
        self.headers: Dict[str, Dict[str, str]] = {}
        self.broken = set()
        self.fail_after: Dict[str, int] = {}
        self.requests = []
        self.responses = []

    def set(self, url: str, body: bytes, last_modified: Optional[str] = None) -> None:
        self.bodies[url] = body
        self.headers[url] = {"Last-Modified": last_modified} if last_modified else {}

    def __call__(self, request, timeout=None):
        url = request.full_url
        self.requests.append(request)
        if url in self.broken or url not in self.bodies:
            raise urllib.error.URLError("no route to host")
        resp = FakeResponse(self.bodies[url], self.headers[url], self.fail_after.get(url))
        self.responses.append(resp)
        return resp


def url_of(source: str, name: Optional[str] = None) -> str:
    files = SOURCES[source].files
    return next(f.url for f in files if name is None or f.name == name)


def full_net() -> FakeNet:
    net = FakeNet()
    net.set(url_of("clinvar"), clinvar_payload(), "Tue, 15 Dec 2026 15:32:54 GMT")
    net.set(url_of("gwas"), gwas_payload(), "Tue, 08 Dec 2026 14:50:00 GMT")
    net.set(url_of("pgx"), pgx_payload(), "Sat, 05 Jul 2025 07:31:53 GMT")
    for remote in SOURCES["cpic"].files:
        table = remote.name[: -len(".json")]
        rows = [{"date": "2026-12-09"}] if table == "change_log" else cp.TABLES[table]
        net.set(remote.url, json.dumps(rows).encode("utf-8"))
    return net
