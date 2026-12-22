"""One update run: fetch each source, compare, and record what changed."""
from __future__ import annotations

import gzip
import io
import json
import os
import re
import threading
import urllib.error
import urllib.request
import zipfile
from typing import Any, Callable, Dict, Iterator, List, Optional, Tuple

from . import db
from .hits import Hit, SourceFormatError, apply_run
from .match_clinvar import match_clinvar
from .match_cpic import match_cpic
from .match_gwas import match_gwas
from .match_pgx import match_pgx
from .sources import SOURCES, download

ORDER = ["clinvar", "gwas", "cpic", "pgx"]

# (hits, version found inside the files or None, extra work for the same transaction)
Matched = Tuple[Iterator[Hit], Optional[str], Optional[Callable]]


def _text(binary) -> io.TextIOWrapper:
    return io.TextIOWrapper(binary, encoding="utf-8", errors="replace", newline="")


def _run_clinvar(paths: Dict[str, str], lookup: db.Lookup) -> Matched:
    def gen() -> Iterator[Hit]:
        with gzip.open(paths["variant_summary.txt.gz"], "rb") as raw:
            for hit in match_clinvar(_text(raw), lookup):
                yield hit

    return gen(), None, None


def _run_gwas(paths: Dict[str, str], lookup: db.Lookup) -> Matched:
    def gen() -> Iterator[Hit]:
        with zipfile.ZipFile(paths["gwas-associations.zip"]) as archive:
            names = [n for n in archive.namelist() if n.lower().endswith(".tsv")]
            if not names:
                raise SourceFormatError("GWAS Catalog: paketissa ei ole TSV-tiedostoa")
            with archive.open(names[0]) as raw:
                for hit in match_gwas(_text(raw), lookup):
                    yield hit

    return gen(), None, None


def _run_pgx(paths: Dict[str, str], lookup: db.Lookup) -> Matched:
    archive = zipfile.ZipFile(paths["clinicalAnnotations.zip"])
    names = archive.namelist()
    for needed in ("clinical_annotations.tsv", "clinical_ann_alleles.tsv"):
        if needed not in names:
            archive.close()
            raise SourceFormatError("ClinPGx: paketista puuttuu %s" % needed)
    created = None
    for name in names:
        m = re.match(r"CREATED_(\d{4}-\d{2}-\d{2})", name)
        if m:
            created = m.group(1)

    def gen() -> Iterator[Hit]:
        with archive:
            with archive.open("clinical_annotations.tsv") as a, archive.open(
                "clinical_ann_alleles.tsv"
            ) as b:
                for hit in match_pgx(_text(a), _text(b), lookup):
                    yield hit

    return gen(), created, None


def _run_cpic(paths: Dict[str, str], lookup: db.Lookup) -> Matched:
    tables: Dict[str, List[dict]] = {}
    for name, path in paths.items():
        with open(path, encoding="utf-8") as fh:
            try:
                tables[name[: -len(".json")]] = json.load(fh)
            except ValueError:
                raise SourceFormatError("CPIC: taulu %s ei ole kelvollista JSONia" % name)
    log = tables.get("change_log") or []
    version = log[0].get("date") if log and isinstance(log[0], dict) else None
    hits, calls = match_cpic(tables, lookup)

    def extra(conn) -> None:
        db.replace_gene_calls(conn, [c.to_dict() for c in calls])

    return iter(hits), version, extra


RUNNERS: Dict[str, Callable[[Dict[str, str], db.Lookup], Matched]] = {
    "clinvar": _run_clinvar,
    "gwas": _run_gwas,
    "cpic": _run_cpic,
    "pgx": _run_pgx,
}


def _explain(err: Exception) -> str:
    if isinstance(err, SourceFormatError):
        return str(err)
    if isinstance(err, (zipfile.BadZipFile, EOFError, gzip.BadGzipFile)):
        return "Ladattu tiedosto on vioittunut. Yritä päivitystä uudelleen."
    if isinstance(err, (urllib.error.URLError, OSError)):
        return "Lataus epäonnistui: %s" % (getattr(err, "reason", None) or err)
    return "Odottamaton virhe: %s: %s" % (type(err).__name__, err)


class Updater:
    def __init__(self, db_path: str, data_dir: str, opener: Callable = urllib.request.urlopen):
        self.db_path = db_path
        self.data_dir = data_dir
        self.opener = opener
        self.lock = threading.Lock()
        self.claimed = False  # a DNA file is being stored; no update may read genotypes now
        self.thread: Optional[threading.Thread] = None
        self.state: Dict[str, Any] = {
            "running": False, "step": "", "source": "", "done_bytes": 0, "total_bytes": 0,
            "results": {}, "errors": {}, "finished": None,
        }

    def claim(self) -> bool:
        """Reserve the database for storing a DNA file. False while an update runs."""
        with self.lock:
            if self.state["running"] or self.claimed:
                return False
            self.claimed = True
            return True

    def release(self) -> None:
        with self.lock:
            self.claimed = False

    def start(self) -> bool:
        with self.lock:
            if self.state["running"] or self.claimed:
                return False
            self.state["running"] = True
        self.thread = threading.Thread(target=self.run, name="dnascan-update", daemon=True)
        self.thread.start()
        return True

    def _progress(self, done: int, total: int) -> None:
        self.state["done_bytes"] = done
        self.state["total_bytes"] = total

    def run(self) -> None:
        self.state.update(running=True, results={}, errors={}, finished=None)
        conn = None
        try:
            conn = db.connect(self.db_path)
            lookup = db.load_lookup(conn)
            for key in ORDER:
                source = SOURCES[key]
                try:
                    self.state.update(step="lataus", source=key, done_bytes=0, total_bytes=0)
                    paths: Dict[str, str] = {}
                    version = ""
                    for remote in source.files:
                        path, file_version = download(
                            remote, os.path.join(self.data_dir, key), self._progress, self.opener
                        )
                        paths[remote.name] = path
                        version = version or file_version
                    self.state.update(step="vertailu", done_bytes=0, total_bytes=0)
                    hits, inner_version, extra = RUNNERS[key](paths, lookup)
                    version = inner_version or version or db.now()[:10]

                    def finish(c, key=key, version=version, extra=extra) -> None:
                        if extra is not None:
                            extra(c)
                        db.set_meta(c, "source_version:" + key, version)
                        db.set_meta(c, "source_updated:" + key, db.now())
                        c.execute("DELETE FROM meta WHERE key = ?", ("source_error:" + key,))

                    self.state["results"][key] = apply_run(conn, key, version, hits, finish)
                except Exception as err:  # one source failing must not stop the others
                    self.state["errors"][key] = _explain(err)
                    # stored so the UI can still say after a restart why a tab is empty
                    with conn:
                        db.set_meta(conn, "source_error:" + key, self.state["errors"][key])
        except Exception as err:
            self.state["errors"]["tietokanta"] = _explain(err)
        finally:
            if conn is not None:
                conn.close()
            self.state.update(running=False, step="", source="", finished=db.now())
