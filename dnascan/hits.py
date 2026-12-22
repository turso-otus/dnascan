"""A hit is one research finding that applies to the user's genotype.

apply_run replaces one source's hits and records what is new, changed or gone
compared with what was stored before.
"""
from __future__ import annotations

import hashlib
import json
import sqlite3
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, Iterable, Optional

from .db import now


class SourceFormatError(ValueError):
    """A downloaded source no longer has the columns or shape the matcher needs."""


@dataclass
class Hit:
    id: str
    source: str
    category: str
    title: str
    gene: str
    rsid: str
    genotype: str
    copies: Optional[int]
    evidence: int
    evidence_label: str
    sort_key: float
    summary: str
    url: str
    detail: Dict[str, Any] = field(default_factory=dict)

    @property
    def tracked(self) -> Dict[str, Any]:
        return self.detail.get("tracked", {})

    def content_hash(self) -> str:
        blob = json.dumps(self.tracked, sort_keys=True, ensure_ascii=False)
        return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def require_columns(header: Iterable[str], needed: Iterable[str], source: str) -> Dict[str, int]:
    """Map column name -> index, or raise naming the source and the missing columns."""
    index = {name.strip(): i for i, name in enumerate(header)}
    missing = [c for c in needed if c not in index]
    if missing:
        raise SourceFormatError(
            "%s: lähdetiedoston muoto on muuttunut (puuttuu: %s)" % (source, ", ".join(missing))
        )
    return index


_COLUMNS = (
    "id, source, category, title, gene, rsid, genotype, copies, evidence, evidence_label, "
    "sort_key, summary, url, detail_json, content_hash, status, prev_json, active, "
    "first_seen, updated"
)


def apply_run(
    conn: sqlite3.Connection,
    source: str,
    version: str,
    new_hits: Iterable[Hit],
    extra: Optional[Callable[[sqlite3.Connection], None]] = None,
) -> Dict[str, Any]:
    stamp = now()
    counts = {"new": 0, "changed": 0, "removed": 0}
    with conn:  # one transaction: a failure anywhere leaves the stored hits as they were
        baseline = (
            conn.execute("SELECT 1 FROM runs WHERE source = ? LIMIT 1", (source,)).fetchone()
            is None
        )
        existing = {
            r["id"]: (r["content_hash"], r["status"], r["active"], r["first_seen"])
            for r in conn.execute(
                "SELECT id, content_hash, status, active, first_seen FROM hits WHERE source = ?",
                (source,),
            )
        }
        originals: Dict[str, Any] = {}

        def original(hid: str):
            """The row as it was before this run touched it (fetched only when needed)."""
            if hid not in originals:
                originals[hid] = conn.execute(
                    "SELECT detail_json, prev_json FROM hits WHERE id = ?", (hid,)
                ).fetchone()
            return originals[hid]

        counted: Dict[str, Optional[str]] = {}
        for hit in new_hits:
            # A source may emit the same id again with better data; the last one wins.
            earlier = counted.get(hit.id)
            if earlier:
                counts[earlier] -= 1
            old = existing.get(hit.id)
            digest = hit.content_hash()
            status = None
            prev_json = None
            first_seen = stamp
            kind = None
            if old is None:
                if not baseline:
                    status = kind = "new"
            else:
                old_hash, old_status, old_active, first_seen = old
                if not old_active:
                    status = kind = "new"
                elif old_hash != digest:
                    if old_status == "new":
                        status = "new"
                    else:
                        status = kind = "changed"
                        before = original(hit.id)
                        # keep the oldest unseen values so the user sees the full change
                        prev_json = before["prev_json"] or json.dumps(
                            json.loads(before["detail_json"] or "{}").get("tracked", {}),
                            sort_keys=True,
                            ensure_ascii=False,
                        )
                else:
                    status = old_status
                    if old_status is not None:
                        prev_json = original(hit.id)["prev_json"]
            if kind:
                counts[kind] += 1
            counted[hit.id] = kind
            conn.execute(
                "INSERT OR REPLACE INTO hits (%s) VALUES (%s)"
                % (_COLUMNS, ", ".join("?" * 20)),
                (
                    hit.id, hit.source, hit.category, hit.title, hit.gene, hit.rsid,
                    hit.genotype, hit.copies, hit.evidence, hit.evidence_label, hit.sort_key,
                    hit.summary, hit.url,
                    json.dumps(hit.detail, sort_keys=True, ensure_ascii=False),
                    digest, status, prev_json, 1, first_seen, stamp,
                ),
            )
        for hid, (_, _, was_active, _) in existing.items():
            if hid not in counted and was_active:
                conn.execute(
                    "UPDATE hits SET active = 0, status = 'removed', updated = ? WHERE id = ?",
                    (stamp, hid),
                )
                counts["removed"] += 1
        if extra is not None:
            extra(conn)
        conn.execute(
            "INSERT INTO runs (started, source, version, new_count, changed_count, "
            "removed_count, baseline) VALUES (?, ?, ?, ?, ?, ?, ?)",
            (stamp, source, version, counts["new"], counts["changed"], counts["removed"],
             1 if baseline else 0),
        )
    result: Dict[str, Any] = dict(counts)
    result["baseline"] = baseline
    return result


def mark_seen(conn: sqlite3.Connection) -> None:
    with conn:
        conn.execute("DELETE FROM hits WHERE active = 0")
        conn.execute("UPDATE hits SET status = NULL, prev_json = NULL WHERE status IS NOT NULL")
