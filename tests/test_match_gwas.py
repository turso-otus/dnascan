from __future__ import annotations

import unittest

from dnascan.db import Lookup
from dnascan.hits import SourceFormatError
from dnascan.match_gwas import match_gwas
from dnascan.parser import Genotype

COLS = [
    "DATE ADDED TO CATALOG", "PUBMEDID", "FIRST AUTHOR", "DATE", "DISEASE/TRAIT", "MAPPED_GENE",
    "STRONGEST SNP-RISK ALLELE", "SNPS", "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
    "OR or BETA", "95% CI (TEXT)", "MAPPED_TRAIT", "STUDY ACCESSION",
]
HEADER = "\t".join(COLS) + "\n"


def row(**kw):
    base = {
        "DATE ADDED TO CATALOG": "2026-01-01", "PUBMEDID": "123", "FIRST AUTHOR": "Smith J",
        "DATE": "2025-12-01", "DISEASE/TRAIT": "Coffee consumption", "MAPPED_GENE": "CYP1A2",
        "STRONGEST SNP-RISK ALLELE": "rs1-C", "SNPS": "rs1", "RISK ALLELE FREQUENCY": "0.3",
        "P-VALUE": "2E-12", "PVALUE_MLOG": "11.7", "OR or BETA": "1.2",
        "95% CI (TEXT)": "[1.1-1.3]", "MAPPED_TRAIT": "coffee consumption measurement",
        "STUDY ACCESSION": "GCST1",
    }
    base.update(kw)
    return "\t".join(base[c] for c in COLS) + "\n"


def lookup(*genos):
    return Lookup.from_rows(37, [Genotype(*g) for g in genos])


def run(lines, lk):
    return list(match_gwas([HEADER] + lines, lk))


class GwasTest(unittest.TestCase):
    def test_hit_when_risk_allele_present(self):
        hits = run([row()], lookup(("rs1", "1", 10, "CT")))
        self.assertEqual(len(hits), 1)
        h = hits[0]
        self.assertTrue(h.id.startswith("gwas:"))
        self.assertEqual(h.source, "gwas")
        self.assertEqual(h.title, "Coffee consumption")
        self.assertEqual(h.category, "coffee consumption measurement")
        self.assertEqual(h.gene, "CYP1A2")
        self.assertEqual(h.copies, 1)
        self.assertEqual(h.evidence_label, "p = 2E-12")
        self.assertEqual(h.evidence, 2)
        self.assertEqual(h.sort_key, 11.7)
        self.assertEqual(h.url, "https://www.ebi.ac.uk/gwas/studies/GCST1")
        self.assertEqual(
            h.tracked,
            {"p_value": "2E-12", "effect": "1.2", "trait": "coffee consumption measurement"},
        )
        self.assertEqual(h.detail["risk_allele"], "C")
        self.assertEqual(h.detail["pubmed"], "123")

    def test_two_copies(self):
        self.assertEqual(run([row()], lookup(("rs1", "1", 10, "CC")))[0].copies, 2)

    def test_no_hit_when_absent(self):
        self.assertEqual(run([row()], lookup(("rs1", "1", 10, "TT"))), [])
        self.assertEqual(run([row()], lookup(("rs2", "1", 10, "CC"))), [])

    def test_weak_pvalue_filtered(self):
        self.assertEqual(run([row(**{"P-VALUE": "5E-6"})], lookup(("rs1", "1", 10, "CC"))), [])

    def test_threshold_is_inclusive(self):
        self.assertEqual(len(run([row(**{"P-VALUE": "5E-8"})], lookup(("rs1", "1", 10, "CC")))), 1)

    def test_unknown_risk_allele_skipped(self):
        line = row(**{"STRONGEST SNP-RISK ALLELE": "rs1-?"})
        self.assertEqual(run([line], lookup(("rs1", "1", 10, "CC"))), [])

    def test_multi_snp_rows_skipped(self):
        for snps, allele in (("rs1; rs2", "rs1-C; rs2-T"), ("rs1 x rs2", "rs1-C x rs2-T")):
            line = row(SNPS=snps, **{"STRONGEST SNP-RISK ALLELE": allele})
            self.assertEqual(run([line], lookup(("rs1", "1", 10, "CC"))), [], snps)

    def test_duplicate_keeps_strongest(self):
        weak = row(**{"P-VALUE": "1E-9", "PVALUE_MLOG": "9"})
        strong = row(**{"P-VALUE": "1E-30", "PVALUE_MLOG": "30"})
        # hits stream out as they are found; a repeat is only emitted when it is
        # stronger, so the last one emitted for an id is always the strongest
        hits = run([weak, strong, weak], lookup(("rs1", "1", 10, "CC")))
        self.assertEqual(len({h.id for h in hits}), 1)
        self.assertEqual([h.tracked["p_value"] for h in hits], ["1E-9", "1E-30"])
        self.assertEqual(hits[-1].evidence, 3)

    def test_streams_without_holding_all_hits(self):
        def lines():
            yield HEADER
            yield row()
            raise AssertionError("first hit must be yielded before the next line is read")

        it = match_gwas(lines(), lookup(("rs1", "1", 10, "CC")))
        self.assertEqual(next(it).title, "Coffee consumption")

    def test_different_studies_are_separate_hits(self):
        hits = run(
            [row(), row(**{"STUDY ACCESSION": "GCST2"})], lookup(("rs1", "1", 10, "CC"))
        )
        self.assertEqual(len({h.id for h in hits}), 2)

    def test_unparseable_pvalue_skipped(self):
        line = row(**{"P-VALUE": "NR"})
        self.assertEqual(run([line], lookup(("rs1", "1", 10, "CC"))), [])

    def test_category_falls_back_to_reported_trait(self):
        hits = run([row(MAPPED_TRAIT="")], lookup(("rs1", "1", 10, "CC")))
        self.assertEqual(hits[0].category, "Coffee consumption")

    def test_missing_column_raises(self):
        with self.assertRaises(SourceFormatError) as ctx:
            list(match_gwas(["SNPS\tFOO\n", "rs1\tx\n"], lookup(("rs1", "1", 10, "CC"))))
        self.assertIn("GWAS", str(ctx.exception))

    def test_header_only_file_is_a_format_error(self):
        with self.assertRaises(SourceFormatError):
            run([], lookup(("rs1", "1", 10, "CT")))


if __name__ == "__main__":
    unittest.main()