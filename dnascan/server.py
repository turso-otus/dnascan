"""Local web server: a small JSON API and one static page.

Listens on 127.0.0.1 only. Requests are also checked by Host and Origin so that
another website open in the same browser cannot read or change anything here.
"""
from __future__ import annotations

import hashlib
import json
import os
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any, Callable, Dict, List, Optional, Tuple
from urllib.parse import parse_qs, urlsplit

from . import db, lang_en, terms_fi
from .explain import explain
from .hits import mark_seen
from .parser import ParseError, parse_23andme
from .sources import SOURCES
from .update import ORDER, Updater

STATIC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static")
MAX_UPLOAD = 200 * 1024 * 1024
DEFAULT_LIMIT = 50
MAX_LIMIT = 200
SEARCH_COLUMNS = ("title", "gene", "rsid", "category", "summary")
FINNISH_SEARCH_COLUMNS = ("category", "title", "summary")
FINNISH_SEARCH_TERMS = 60
KINDS = {"traits": 0, "measurements": 1}


def _int(value: Optional[str], default: int, low: int, high: int) -> int:
    try:
        return max(low, min(high, int(value)))  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return default


def _like(term: str) -> str:
    escaped = term.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_")
    return "%" + escaped + "%"


class Handler(BaseHTTPRequestHandler):
    server_version = "dnascan"
    protocol_version = "HTTP/1.1"
    lang = lang_en.DEFAULT  # the language of the request being handled, from "?lang="

    def log_message(self, format, *args):  # keep the terminal quiet
        pass

    # --- plumbing -----------------------------------------------------------

    def _send(self, status: int, body: bytes, ctype: str) -> None:
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        # no other site may put this app in a frame and steer clicks onto it
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Content-Security-Policy", "frame-ancestors 'none'")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, status: int, payload: Any) -> None:
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self._send(status, body, "application/json; charset=utf-8")

    def _t(self, message: Any) -> Any:
        """One of the app's own texts in the language the request asked for."""
        return lang_en.text(message) if self.lang == "en" else message

    def _error(self, status: int, message: str) -> None:
        self.close_connection = True  # any unread request body is discarded with the socket
        self._json(status, {"error": self._t(message)})

    def _query(self) -> Tuple[str, Dict[str, str]]:
        url = urlsplit(self.path)
        query = {k: v[-1] for k, v in parse_qs(url.query).items()}
        self.lang = lang_en.pick(query.get("lang"))
        return url.path, query

    def _allowed(self, post: bool) -> bool:
        port = self.server.server_address[1]
        hosts = {"127.0.0.1:%d" % port, "localhost:%d" % port}
        if self.headers.get("Host") not in hosts:
            return False
        origin = self.headers.get("Origin")
        if post and origin is not None and origin not in {"http://" + h for h in hosts}:
            return False
        return True

    def _db(self):
        conn = db.connect(self.server.db_path)
        glossary = self.server.glossary
        conn.create_function(
            "is_measurement", 1, lambda category: int(terms_fi.is_measurement(category or "", glossary))
        )
        return conn

    # --- routing ------------------------------------------------------------

    def do_GET(self) -> None:
        path, query = self._query()
        if not self._allowed(post=False):
            return self._error(403, "Pyyntö hylätty")
        routes: Dict[str, Callable[[Dict[str, str]], None]] = {
            "/": self._index,
            "/api/status": self._status,
            "/api/hits": self._hits,
            "/api/categories": self._categories,
            "/api/genes": self._genes,
        }
        handler = routes.get(path)
        if handler is None:
            return self._error(404, "Ei löydy")
        handler(query)

    def do_POST(self) -> None:
        path, _ = self._query()
        if not self._allowed(post=True):
            return self._error(403, "Pyyntö hylätty")
        if path == "/api/upload":
            return self._upload()
        self._drain()
        if path == "/api/update":
            return self._update()
        if path == "/api/seen":
            if self.server.updater.state["running"]:
                return self._error(409, "Päivitys on käynnissä. Merkitse osumat nähdyiksi, kun se on valmis.")
            conn = self._db()
            try:
                mark_seen(conn)
            finally:
                conn.close()
            return self._json(200, {"ok": True})
        self._error(404, "Ei löydy")

    def _drain(self) -> None:
        length = _int(self.headers.get("Content-Length"), 0, 0, 1 << 20)
        if length:
            self.rfile.read(length)

    # --- handlers -----------------------------------------------------------

    def _index(self, query: Dict[str, str]) -> None:
        with open(os.path.join(STATIC, "index.html"), "rb") as fh:
            self._send(200, fh.read(), "text/html; charset=utf-8")

    def _status(self, query: Dict[str, str]) -> None:
        conn = self._db()
        try:
            count = db.get_meta(conn, "file_count")
            build = db.get_meta(conn, "file_build")
            file_info = None
            if count is not None:
                file_info = {
                    "count": int(count),
                    "build": int(build) if build else None,
                    "loaded": db.get_meta(conn, "file_loaded"),
                }
            counts = {key: 0 for key in ORDER}
            for row in conn.execute(
                "SELECT source, COUNT(*) AS n FROM hits WHERE active = 1 GROUP BY source"
            ):
                counts[row["source"]] = row["n"]
            counts["news"] = conn.execute(
                "SELECT COUNT(*) FROM hits WHERE status IS NOT NULL"
            ).fetchone()[0]
            sources = {
                key: {
                    "label": SOURCES[key].label,
                    "homepage": SOURCES[key].homepage,
                    "license": self._t(SOURCES[key].license),
                    "version": db.get_meta(conn, "source_version:" + key),
                    "updated": db.get_meta(conn, "source_updated:" + key),
                    "error": self._t(db.get_meta(conn, "source_error:" + key)),
                }
                for key in ORDER
            }
        finally:
            conn.close()
        update = dict(self.server.updater.state)
        update["errors"] = {key: self._t(text) for key, text in dict(update.get("errors") or {}).items()}
        self._json(200, {"file": file_info, "sources": sources, "counts": counts, "update": update})

    def _where(self, query: Dict[str, str]) -> Tuple[str, List[Any]]:
        clauses: List[str] = []
        args: List[Any] = []
        if query.get("news"):
            clauses.append("status IS NOT NULL")
        else:
            clauses.append("active = 1")
        sources = [s for s in query.get("source", "").split(",") if s in SOURCES]
        if query.get("source"):
            if not sources:
                clauses.append("0")
            else:
                clauses.append("source IN (%s)" % ", ".join("?" * len(sources)))
                args += sources
        term = query.get("q", "").strip()
        if term:
            # Also the hits whose trait or condition is known by this word in Finnish. The
            # English name is in the category of a research hit, in the title of a ClinVar
            # hit and in the text of a ClinPGx annotation.
            finnish = terms_fi.search_categories(term, self.server.glossary, limit=FINNISH_SEARCH_TERMS)
            clauses.append(
                "(" + " OR ".join(
                    ["%s LIKE ? ESCAPE '\\'" % c for c in SEARCH_COLUMNS]
                    + ["%s LIKE ? ESCAPE '\\'" % c for _ in finnish for c in FINNISH_SEARCH_COLUMNS]
                ) + ")"
            )
            args += [_like(term)] * len(SEARCH_COLUMNS)
            args += [_like(english) for english in finnish for _ in FINNISH_SEARCH_COLUMNS]
        if query.get("min_evidence"):
            clauses.append("evidence >= ?")
            args.append(_int(query["min_evidence"], 0, 0, 99))
        if query.get("category"):
            clauses.append("category = ?")
            args.append(query["category"])
        # only research associations are split into measurements and other traits
        if query.get("kind") in KINDS:
            clauses.append("(source != 'gwas' OR is_measurement(category) = ?)")
            args.append(KINDS[query["kind"]])
        return " AND ".join(clauses), args

    def _hits(self, query: Dict[str, str]) -> None:
        where, args = self._where(query)
        limit = _int(query.get("limit"), DEFAULT_LIMIT, 1, MAX_LIMIT)
        offset = _int(query.get("offset"), 0, 0, 10 ** 9)
        order = "sort_key DESC, title, id"
        if query.get("news"):
            order = (
                "CASE status WHEN 'new' THEN 0 WHEN 'changed' THEN 1 ELSE 2 END, " + order
            )
        conn = self._db()
        try:
            total = conn.execute("SELECT COUNT(*) FROM hits WHERE " + where, args).fetchone()[0]
            rows = conn.execute(
                "SELECT * FROM hits WHERE %s ORDER BY %s LIMIT ? OFFSET ?" % (where, order),
                args + [limit, offset],
            ).fetchall()
        finally:
            conn.close()
        items = []
        for row in rows:
            item = dict(row)
            item["detail"] = json.loads(item.pop("detail_json") or "{}")
            prev = item.pop("prev_json")
            item["prev"] = json.loads(prev) if prev else None
            item.pop("content_hash", None)
            # worked out here rather than stored, so rewording never looks like a changed hit
            item["explain"] = explain(item, self.server.glossary, self.lang)
            item["evidence_label"] = self._t(item.get("evidence_label"))
            items.append(item)
        self._json(200, {"total": total, "items": items})

    def _categories(self, query: Dict[str, str]) -> None:
        where, args = self._where({"source": query.get("source", ""), "kind": query.get("kind", "")})
        conn = self._db()
        try:
            rows = conn.execute(
                "SELECT category, COUNT(*) AS n FROM hits WHERE %s GROUP BY category "
                "ORDER BY n DESC, category LIMIT 500" % where,
                args,
            ).fetchall()
        finally:
            conn.close()
        glossary = self.server.glossary
        # the sources' own names are English: only the Finnish page gets a translated label
        self._json(200, [
            {"category": r["category"], "count": r["n"],
             "label": terms_fi.category_fi(r["category"] or "", glossary) if self.lang == "fi" else None}
            for r in rows
        ])

    def _genes(self, query: Dict[str, str]) -> None:
        conn = self._db()
        try:
            calls = db.list_gene_calls(conn)
        finally:
            conn.close()
        self._json(200, [lang_en.gene_call(c) for c in calls] if self.lang == "en" else calls)

    def _upload(self) -> None:
        # Held until the file is stored, so an update can't start on the old genotypes
        # and then write their hits under the new file.
        if not self.server.updater.claim():
            return self._error(409, "Päivitys on käynnissä. Odota, että se valmistuu.")
        try:
            length = _int(self.headers.get("Content-Length"), -1, -1, 1 << 62)
            if length < 0:
                return self._error(411, "Tiedoston koko puuttuu pyynnöstä")
            if length > self.server.max_upload:
                return self._error(413, "Tiedosto on liian suuri ollakseen 23andMe-raakadataa")
            raw = self.rfile.read(length)
            try:
                build, rows = parse_23andme(raw.decode("utf-8", errors="replace").splitlines())
            except ParseError as err:
                return self._json(400, {"error": self._t(str(err))})
            conn = self._db()
            try:
                db.replace_genotypes(conn, build, rows, hashlib.sha256(raw).hexdigest())
            finally:
                conn.close()
            self._json(200, {"count": len(rows), "build": build})
        finally:
            self.server.updater.release()

    def _update(self) -> None:
        conn = self._db()
        try:
            loaded = db.get_meta(conn, "file_count") is not None
        finally:
            conn.close()
        if not loaded:
            return self._json(400, {"error": self._t("Valitse ensin raakadatatiedosto.")})
        if not self.server.updater.start():
            return self._json(409, {"error": self._t("Päivitys on jo käynnissä.")})
        self._json(200, {"ok": True})


class Server(ThreadingHTTPServer):
    daemon_threads = True
    db_path: str
    updater: Updater
    max_upload: int
    glossary: Optional[terms_fi.Glossary]  # None: the shipped glossary


def make_server(
    db_path: str,
    data_dir: str,
    port: int = 8765,
    opener: Callable = urllib.request.urlopen,
    glossary: Optional[terms_fi.Glossary] = None,
) -> Server:
    parent = os.path.dirname(os.path.abspath(db_path))
    os.makedirs(parent, exist_ok=True)
    db.connect(db_path).close()
    server = Server(("127.0.0.1", port), Handler)
    server.db_path = db_path
    server.updater = Updater(db_path, data_dir, opener=opener)
    server.max_upload = MAX_UPLOAD
    server.glossary = glossary
    return server
