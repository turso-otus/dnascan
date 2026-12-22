from __future__ import annotations

import os
import tempfile
import unittest

import fakes
import test_match_clinvar as cv
import test_match_gwas as gw
from dnascan import db
from dnascan.sources import SOURCES, Remote, download
from dnascan.update import Updater


def read(path):
    with open(path, "rb") as fh:
        return fh.read()


class DownloadTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = self.tmp.name
        self.remote = Remote("file.bin", "https://example.org/file.bin")
        self.net = fakes.FakeNet()

    def tearDown(self):
        self.tmp.cleanup()

    def test_download_writes_file_and_version(self):
        self.net.set(self.remote.url, b"hello", "Tue, 15 Dec 2026 15:32:54 GMT")
        seen = []
        path, version = download(self.remote, self.dir, lambda d, t: seen.append((d, t)), self.net)
        self.assertEqual(read(path), b"hello")
        self.assertEqual(version, "2026-12-15")
        self.assertEqual(seen[-1], (5, 5))

    def test_request_carries_nothing_but_a_generic_client_name(self):
        self.net.set(self.remote.url, b"hello")
        download(self.remote, self.dir, lambda d, t: None, self.net)
        req = self.net.requests[0]
        self.assertEqual(req.full_url, self.remote.url)
        self.assertIsNone(req.data)
        self.assertEqual(dict(req.header_items()), {"User-agent": "dnascan"})

    def test_interrupted_download_leaves_no_part_and_keeps_old(self):
        self.net.set(self.remote.url, b"old content", "Tue, 15 Dec 2026 15:32:54 GMT")
        path, _ = download(self.remote, self.dir, lambda d, t: None, self.net)
        self.net.set(self.remote.url, b"new content!!", "Wed, 16 Dec 2026 10:00:00 GMT")
        self.net.fail_after[self.remote.url] = 3
        with self.assertRaises(OSError):
            download(self.remote, self.dir, lambda d, t: None, self.net)
        self.assertEqual(read(path), b"old content")
        self.assertEqual(sorted(os.listdir(self.dir)), ["file.bin", "file.bin.version"])

    def test_skips_download_when_version_unchanged(self):
        self.net.set(self.remote.url, b"hello", "Tue, 15 Dec 2026 15:32:54 GMT")
        download(self.remote, self.dir, lambda d, t: None, self.net)
        path, version = download(self.remote, self.dir, lambda d, t: None, self.net)
        self.assertEqual(self.net.responses[-1].bytes_read, 0)
        self.assertEqual(version, "2026-12-15")
        self.assertEqual(read(path), b"hello")

    def test_redownloads_when_no_version_header(self):
        self.net.set(self.remote.url, b"one")
        download(self.remote, self.dir, lambda d, t: None, self.net)
        self.net.set(self.remote.url, b"two")
        path, version = download(self.remote, self.dir, lambda d, t: None, self.net)
        self.assertEqual(read(path), b"two")
        self.assertEqual(version, "")


class UpdaterTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.db_path = os.path.join(self.tmp.name, "t.db")
        self.data_dir = os.path.join(self.tmp.name, "sources")
        conn = db.connect(self.db_path)
        db.replace_genotypes(conn, 37, fakes.GENOTYPES, "hash-a")
        conn.close()
        self.net = fakes.full_net()

    def tearDown(self):
        self.tmp.cleanup()

    def updater(self):
        return Updater(self.db_path, self.data_dir, opener=self.net)

    def query(self, sql, *args):
        conn = db.connect(self.db_path)
        try:
            return [dict(r) for r in conn.execute(sql, args)]
        finally:
            conn.close()

    def test_updater_runs_all_sources_and_records_baseline(self):
        up = self.updater()
        up.run()
        self.assertEqual(up.state["errors"], {})
        self.assertEqual(sorted(up.state["results"]), ["clinvar", "cpic", "gwas", "pgx"])
        self.assertTrue(all(r["baseline"] for r in up.state["results"].values()))
        self.assertFalse(up.state["running"])
        counts = {r["source"]: r["n"] for r in self.query(
            "SELECT source, COUNT(*) n FROM hits GROUP BY source")}
        self.assertEqual(counts, {"clinvar": 1, "gwas": 1, "pgx": 1, "cpic": 2})
        versions = {r["key"]: r["value"] for r in self.query(
            "SELECT key, value FROM meta WHERE key LIKE 'source_version:%'")}
        self.assertEqual(
            versions,
            {
                "source_version:clinvar": "2026-12-15",
                "source_version:gwas": "2026-12-08",
                "source_version:pgx": "2025-07-05",
                "source_version:cpic": "2026-12-09",
            },
        )

    def test_gene_calls_are_stored(self):
        self.updater().run()
        calls = {r["gene"]: r for r in self.query("SELECT * FROM gene_calls")}
        self.assertEqual(calls["GENEA"]["status"], "arvioitu")
        self.assertEqual(calls["HLA-X"]["status"], "ei arvioitavissa")
        conn = db.connect(self.db_path)
        listed = {c["gene"]: c for c in db.list_gene_calls(conn)}
        conn.close()
        self.assertEqual(listed["GENEA"]["diplotypes"], ["*2/*2"])
        self.assertEqual(listed["GENEA"]["phenotype"], "Poor Metabolizer")

    def test_second_run_detects_new_hit(self):
        self.updater().run()
        self.net.set(
            fakes.url_of("clinvar"),
            fakes.clinvar_payload(cv.row(), cv.row(VariationID="5002", PhenotypeList="Condition B")),
            "Wed, 16 Dec 2026 10:00:00 GMT",
        )
        up = self.updater()
        up.run()
        self.assertEqual(up.state["results"]["clinvar"]["new"], 1)
        self.assertEqual(up.state["results"]["gwas"]["new"], 0)
        rows = self.query("SELECT id FROM hits WHERE status = 'new'")
        self.assertEqual(rows, [{"id": "clinvar:5002"}])

    def test_updater_continues_after_one_source_fails(self):
        self.updater().run()
        self.net.broken.add(fakes.url_of("clinvar"))
        up = self.updater()
        up.run()
        self.assertEqual(list(up.state["errors"]), ["clinvar"])
        self.assertIn("Lataus epäonnistui", up.state["errors"]["clinvar"])
        self.assertEqual(sorted(up.state["results"]), ["cpic", "gwas", "pgx"])
        kept = self.query("SELECT status, active FROM hits WHERE source = 'clinvar'")
        self.assertEqual(kept, [{"status": None, "active": 1}])

    def test_source_error_is_stored_and_cleared_by_the_next_success(self):
        self.net.broken.add(fakes.url_of("clinvar"))
        self.updater().run()
        stored = self.query("SELECT value FROM meta WHERE key = 'source_error:clinvar'")
        self.assertIn("Lataus epäonnistui", stored[0]["value"])
        self.assertEqual(self.query("SELECT value FROM meta WHERE key = 'source_error:gwas'"), [])
        self.net.broken.clear()
        self.updater().run()
        stored = self.query("SELECT value FROM meta WHERE key = 'source_error:clinvar'")
        self.assertIn(stored, ([], [{"value": None}]))

    def test_running_flag_cleared_when_database_cannot_be_opened(self):
        up = Updater(os.path.join(self.tmp.name, "missing-dir", "t.db"), self.data_dir, opener=self.net)
        up.run()
        self.assertFalse(up.state["running"])
        self.assertTrue(up.state["errors"])

    def test_start_refused_while_claimed(self):
        up = self.updater()
        self.assertTrue(up.claim())
        self.assertFalse(up.claim())
        self.assertFalse(up.start())
        up.release()
        self.assertTrue(up.start())
        up.thread.join(timeout=30)


    def test_format_error_reported_by_source_name(self):
        self.updater().run()
        self.net.set(
            fakes.url_of("gwas"), fakes.gwas_payload(header="SNPS\tFOO\n"),
            "Wed, 16 Dec 2026 10:00:00 GMT",
        )
        up = self.updater()
        up.run()
        self.assertIn("GWAS", up.state["errors"]["gwas"])
        kept = self.query("SELECT active FROM hits WHERE source = 'gwas'")
        self.assertEqual(kept, [{"active": 1}])

    def test_corrupt_archive_reported_not_raised(self):
        self.net.set(fakes.url_of("gwas"), b"this is not a zip file")
        up = self.updater()
        up.run()
        self.assertIn("gwas", up.state["errors"])
        self.assertIn("clinvar", up.state["results"])

    def test_start_runs_in_background_and_refuses_second_start(self):
        up = self.updater()
        self.assertTrue(up.start())
        up.thread.join(timeout=30)
        self.assertFalse(up.state["running"])
        self.assertEqual(sorted(up.state["results"]), ["clinvar", "cpic", "gwas", "pgx"])
        up.state["running"] = True
        self.assertFalse(up.start())

    def test_sources_are_fixed_https_urls(self):
        for src in SOURCES.values():
            for remote in src.files:
                self.assertTrue(remote.url.startswith("https://"), remote.url)


if __name__ == "__main__":
    unittest.main()
