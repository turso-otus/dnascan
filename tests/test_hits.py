from __future__ import annotations

import json
import os
import tempfile
import unittest

from dnascan import db
from dnascan.hits import Hit, apply_run, mark_seen
from dnascan.parser import Genotype


def make_hit(hid="clinvar:1", source="clinvar", significance="Pathogenic", **kw):
    base = dict(
        id=hid,
        source=source,
        category="patogeeninen",
        title="Example condition",
        gene="GENE1",
        rsid="rs1",
        genotype="AG",
        copies=1,
        evidence=2,
        evidence_label="2 tähteä",
        sort_key=2.0,
        summary="",
        url="https://example.org/1",
        detail={"tracked": {"significance": significance}},
    )
    base.update(kw)
    return Hit(**base)


class HitsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.conn = db.connect(os.path.join(self.tmp.name, "t.db"))

    def tearDown(self):
        self.conn.close()
        self.tmp.cleanup()

    def rows(self):
        return {r["id"]: r for r in self.conn.execute("SELECT * FROM hits")}

    def test_first_run_is_baseline(self):
        res = apply_run(self.conn, "clinvar", "v1", [make_hit()])
        self.assertTrue(res["baseline"])
        self.assertEqual((res["new"], res["changed"], res["removed"]), (0, 0, 0))
        row = self.rows()["clinvar:1"]
        self.assertIsNone(row["status"])
        self.assertEqual(row["active"], 1)

    def test_new_hit_flagged(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        res = apply_run(self.conn, "clinvar", "v2", [make_hit(), make_hit("clinvar:2")])
        self.assertFalse(res["baseline"])
        self.assertEqual(res["new"], 1)
        self.assertEqual(self.rows()["clinvar:2"]["status"], "new")
        self.assertIsNone(self.rows()["clinvar:1"]["status"])

    def test_changed_hit_keeps_previous_values(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        res = apply_run(self.conn, "clinvar", "v2", [make_hit(significance="Likely pathogenic")])
        self.assertEqual(res["changed"], 1)
        row = self.rows()["clinvar:1"]
        self.assertEqual(row["status"], "changed")
        self.assertEqual(json.loads(row["prev_json"]), {"significance": "Pathogenic"})
        self.assertEqual(
            json.loads(row["detail_json"])["tracked"], {"significance": "Likely pathogenic"}
        )

    def test_missing_hit_marked_removed(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit(), make_hit("clinvar:2")])
        res = apply_run(self.conn, "clinvar", "v2", [make_hit()])
        self.assertEqual(res["removed"], 1)
        row = self.rows()["clinvar:2"]
        self.assertEqual((row["status"], row["active"]), ("removed", 0))

    def test_unchanged_hit_untouched(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        res = apply_run(self.conn, "clinvar", "v2", [make_hit()])
        self.assertEqual((res["new"], res["changed"], res["removed"]), (0, 0, 0))
        self.assertIsNone(self.rows()["clinvar:1"]["status"])

    def test_new_hit_stays_new_when_it_changes_before_being_seen(self):
        apply_run(self.conn, "clinvar", "v1", [])
        apply_run(self.conn, "clinvar", "v2", [make_hit()])
        apply_run(self.conn, "clinvar", "v3", [make_hit(significance="Likely pathogenic")])
        self.assertEqual(self.rows()["clinvar:1"]["status"], "new")

    def test_removed_hit_that_returns_is_new(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        apply_run(self.conn, "clinvar", "v2", [])
        apply_run(self.conn, "clinvar", "v3", [make_hit()])
        row = self.rows()["clinvar:1"]
        self.assertEqual((row["status"], row["active"]), ("new", 1))

    def test_mark_seen_clears_and_purges_removed(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit(), make_hit("clinvar:2")])
        apply_run(self.conn, "clinvar", "v2", [make_hit(significance="Benign-ish"), make_hit("clinvar:3")])
        mark_seen(self.conn)
        rows = self.rows()
        self.assertEqual(sorted(rows), ["clinvar:1", "clinvar:3"])
        self.assertTrue(all(r["status"] is None for r in rows.values()))

    def test_sources_are_independent(self):
        apply_run(self.conn, "gwas", "v1", [make_hit("gwas:1", source="gwas")])
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        apply_run(self.conn, "clinvar", "v2", [])
        row = self.rows()["gwas:1"]
        self.assertEqual((row["status"], row["active"]), (None, 1))

    def test_repeated_id_in_one_run_last_wins_and_counts_once(self):
        apply_run(self.conn, "clinvar", "v1", [])
        res = apply_run(
            self.conn, "clinvar", "v2",
            [make_hit(significance="first"), make_hit(significance="second")],
        )
        self.assertEqual((res["new"], res["changed"], res["removed"]), (1, 0, 0))
        row = self.rows()["clinvar:1"]
        self.assertEqual(json.loads(row["detail_json"])["tracked"], {"significance": "second"})

    def test_repeated_id_that_ends_unchanged_is_not_counted(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        res = apply_run(
            self.conn, "clinvar", "v2", [make_hit(significance="other"), make_hit()]
        )
        self.assertEqual((res["new"], res["changed"], res["removed"]), (0, 0, 0))
        self.assertIsNone(self.rows()["clinvar:1"]["status"])

    def test_run_is_recorded(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        apply_run(self.conn, "clinvar", "v2", [make_hit(), make_hit("clinvar:2")])
        runs = list(self.conn.execute("SELECT * FROM runs ORDER BY id"))
        self.assertEqual([r["version"] for r in runs], ["v1", "v2"])
        self.assertEqual([r["baseline"] for r in runs], [1, 0])
        self.assertEqual(runs[1]["new_count"], 1)

    def test_failed_run_rolls_back(self):
        apply_run(self.conn, "clinvar", "v1", [make_hit()])

        def broken():
            yield make_hit("clinvar:9")
            raise RuntimeError("source broke")

        with self.assertRaises(RuntimeError):
            apply_run(self.conn, "clinvar", "v2", broken())
        rows = self.rows()
        self.assertEqual(sorted(rows), ["clinvar:1"])
        self.assertEqual((rows["clinvar:1"]["status"], rows["clinvar:1"]["active"]), (None, 1))
        self.assertEqual(self.conn.execute("SELECT COUNT(*) FROM runs").fetchone()[0], 1)


class GenotypeStoreTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.conn = db.connect(os.path.join(self.tmp.name, "t.db"))
        self.rows = [Genotype("rs1", "1", 100, "AG"), Genotype("i7", "MT", 5, "A")]

    def tearDown(self):
        self.conn.close()
        self.tmp.cleanup()

    def test_lookup_by_rsid_and_position(self):
        db.replace_genotypes(self.conn, 37, self.rows, "hash-a")
        lookup = db.load_lookup(self.conn)
        self.assertEqual(lookup.build, 37)
        self.assertEqual(lookup.by_rsid["rs1"].gt, "AG")
        self.assertEqual(lookup.by_pos[("MT", 5)].rsid, "i7")

    def test_new_file_resets_hits(self):
        db.replace_genotypes(self.conn, 37, self.rows, "hash-a")
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        db.replace_genotypes(self.conn, 37, self.rows[:1], "hash-b")
        self.assertEqual(self.conn.execute("SELECT COUNT(*) FROM hits").fetchone()[0], 0)
        self.assertEqual(self.conn.execute("SELECT COUNT(*) FROM runs").fetchone()[0], 0)
        self.assertEqual(len(db.load_lookup(self.conn).by_rsid), 1)

    def test_same_file_keeps_hits(self):
        db.replace_genotypes(self.conn, 37, self.rows, "hash-a")
        apply_run(self.conn, "clinvar", "v1", [make_hit()])
        db.replace_genotypes(self.conn, 37, self.rows, "hash-a")
        self.assertEqual(self.conn.execute("SELECT COUNT(*) FROM hits").fetchone()[0], 1)

    def test_build_none_roundtrips(self):
        db.replace_genotypes(self.conn, None, self.rows, "hash-a")
        self.assertIsNone(db.load_lookup(self.conn).build)


if __name__ == "__main__":
    unittest.main()
