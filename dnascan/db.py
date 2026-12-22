"""SQLite storage. Everything the app knows about the user lives in this one local file."""
from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple

from .parser import Genotype

SCHEMA = """
CREATE TABLE IF NOT EXISTS genotypes (
    rsid TEXT PRIMARY KEY, chrom TEXT NOT NULL, pos INTEGER NOT NULL, gt TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS hits (
    id TEXT PRIMARY KEY,
    source TEXT NOT NULL,
    category TEXT, title TEXT, gene TEXT, rsid TEXT, genotype TEXT,
    copies INTEGER, evidence INTEGER, evidence_label TEXT, sort_key REAL,
    summary TEXT, url TEXT, detail_json TEXT, content_hash TEXT,
    status TEXT, prev_json TEXT, active INTEGER NOT NULL DEFAULT 1,
    first_seen TEXT, updated TEXT
);
CREATE INDEX IF NOT EXISTS hits_source ON hits (source, active, sort_key);
CREATE INDEX IF NOT EXISTS hits_status ON hits (status);
CREATE TABLE IF NOT EXISTS runs (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    started TEXT, source TEXT, version TEXT,
    new_count INTEGER, changed_count INTEGER, removed_count INTEGER, baseline INTEGER
);
CREATE TABLE IF NOT EXISTS gene_calls (
    gene TEXT PRIMARY KEY, status TEXT NOT NULL, call_json TEXT NOT NULL
);
"""


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def connect(path: str) -> sqlite3.Connection:
    conn = sqlite3.connect(path, timeout=30)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA journal_mode=WAL")
    conn.executescript(SCHEMA)
    return conn


def get_meta(conn: sqlite3.Connection, key: str) -> Optional[str]:
    row = conn.execute("SELECT value FROM meta WHERE key = ?", (key,)).fetchone()
    return row["value"] if row else None


def set_meta(conn: sqlite3.Connection, key: str, value: Optional[str]) -> None:
    conn.execute("INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)", (key, value))


def replace_genotypes(
    conn: sqlite3.Connection, build: Optional[int], rows: List[Genotype], file_hash: str
) -> None:
    """Store a DNA file. A different file than last time invalidates every stored hit."""
    with conn:
        if get_meta(conn, "file_hash") != file_hash:
            conn.execute("DELETE FROM hits")
            conn.execute("DELETE FROM runs")
            conn.execute("DELETE FROM gene_calls")
            # no source has been compared against this file yet
            conn.execute(
                "DELETE FROM meta WHERE key LIKE 'source_version:%' "
                "OR key LIKE 'source_updated:%' OR key LIKE 'source_error:%'"
            )
        conn.execute("DELETE FROM genotypes")
        conn.executemany("INSERT OR REPLACE INTO genotypes VALUES (?, ?, ?, ?)", rows)
        set_meta(conn, "file_hash", file_hash)
        set_meta(conn, "file_build", None if build is None else str(build))
        set_meta(conn, "file_loaded", now())
        set_meta(conn, "file_count", str(len(rows)))


@dataclass
class Lookup:
    build: Optional[int] = None
    by_rsid: Dict[str, Genotype] = field(default_factory=dict)
    by_pos: Dict[Tuple[str, int], Genotype] = field(default_factory=dict)

    @classmethod
    def from_rows(cls, build: Optional[int], rows: List[Genotype]) -> "Lookup":
        lookup = cls(build=build)
        for g in rows:
            lookup.by_rsid[g.rsid] = g
            lookup.by_pos[(g.chrom, g.pos)] = g
        return lookup


def load_lookup(conn: sqlite3.Connection) -> Lookup:
    build = get_meta(conn, "file_build")
    rows = [
        Genotype(r["rsid"], r["chrom"], r["pos"], r["gt"])
        for r in conn.execute("SELECT rsid, chrom, pos, gt FROM genotypes")
    ]
    return Lookup.from_rows(int(build) if build else None, rows)


def replace_gene_calls(conn: sqlite3.Connection, calls: List[Dict[str, Any]]) -> None:
    """Runs inside the caller's transaction."""
    conn.execute("DELETE FROM gene_calls")
    conn.executemany(
        "INSERT INTO gene_calls (gene, status, call_json) VALUES (?, ?, ?)",
        [(c["gene"], c["status"], json.dumps(c, ensure_ascii=False)) for c in calls],
    )


def list_gene_calls(conn: sqlite3.Connection) -> List[Dict[str, Any]]:
    return [
        json.loads(r["call_json"])
        for r in conn.execute("SELECT call_json FROM gene_calls ORDER BY gene")
    ]
