from __future__ import annotations

import unittest

from dnascan.db import Lookup
from dnascan.hits import SourceFormatError
from dnascan.match_pgx import match_pgx
from dnascan.parser import Genotype

ANN_HEADER = (
    "Clinical Annotation ID\tVariant/Haplotypes\tGene\tLevel of Evidence\tPhenotype Category"
    "\tDrug(s)\tPhenotype(s)\tURL\n"
)
ALLELE_HEADER = "Clinical Annotation ID\tGenotype/Allele\tAnnotation Text\tAllele Function\n"


def ann(aid="900", variant="rs1", level="1A", drugs="simvastatin"):
    return "%s\t%s\tGENE1\t%s\tToxicity\t%s\tMyopathy\thttps://example.org/%s\n" % (
        aid, variant, level, drugs, aid,
    )


def allele(aid="900", gt="CT", text="CT text"):
    return "%s\t%s\t%s\t\n" % (aid, gt, text)


def lookup(*genos):
    return Lookup.from_rows(37, [Genotype(*g) for g in genos])


def run(anns, alleles, lk):
    return list(match_pgx([ANN_HEADER] + anns, [ALLELE_HEADER] + alleles, lk))


class PgxTest(unittest.TestCase):
    def test_matches_genotype_regardless_of_order(self):
        hits = run(
            [ann()],
            [allele(gt="CC", text="CC text"), allele(gt="CT", text="CT text")],
            lookup(("rs1", "1", 10, "TC")),
        )
        self.assertEqual(len(hits), 1)
        h = hits[0]
        self.assertEqual(h.id, "pgx:900")
        self.assertEqual(h.source, "pgx")
        self.assertEqual(h.title, "simvastatin")
        self.assertEqual(h.category, "Toxicity")
        self.assertEqual(h.gene, "GENE1")
        self.assertEqual(h.rsid, "rs1")
        self.assertEqual(h.summary, "CT text")
        self.assertEqual(h.evidence, 4)
        self.assertEqual(h.evidence_label, "Taso 1A")
        self.assertEqual(h.url, "https://example.org/900")
        self.assertEqual(h.tracked, {"level": "1A", "text": "CT text", "drugs": "simvastatin"})

    def test_no_match_other_genotype(self):
        self.assertEqual(run([ann()], [allele(gt="CC")], lookup(("rs1", "1", 10, "TT"))), [])

    def test_no_match_when_snp_not_on_chip(self):
        self.assertEqual(run([ann()], [allele(gt="CC")], lookup(("rs2", "1", 10, "CC"))), [])

    def test_haplotype_annotations_skipped(self):
        for variant in ("CYP2D6*1, CYP2D6*4", "rs1, rs2", "HLA-B*57:01"):
            self.assertEqual(
                run([ann(variant=variant)], [allele(gt="CC")], lookup(("rs1", "1", 10, "CC"))),
                [],
                variant,
            )

    def test_hemizygous_matches_single_allele_row(self):
        hits = run([ann()], [allele(gt="C", text="C text")], lookup(("rs1", "X", 10, "C")))
        self.assertEqual(hits[0].summary, "C text")

    def test_non_base_genotype_rows_ignored(self):
        self.assertEqual(
            run([ann()], [allele(gt="del/del")], lookup(("rs1", "1", 10, "DD"))), []
        )

    def test_level_mapping(self):
        lk = lookup(("rs1", "1", 10, "CT"))
        for level, score in (("1A", 4), ("1B", 4), ("2A", 3), ("2B", 3), ("3", 2), ("4", 1)):
            h = run([ann(level=level)], [allele()], lk)[0]
            self.assertEqual(h.evidence, score, level)

    def test_missing_column_raises(self):
        with self.assertRaises(SourceFormatError) as ctx:
            list(match_pgx(["Foo\tBar\n"], [ALLELE_HEADER], lookup(("rs1", "1", 10, "CT"))))
        self.assertIn("ClinPGx", str(ctx.exception))

    def test_header_only_files_are_a_format_error(self):
        with self.assertRaises(SourceFormatError):
            run([], [allele()], lookup(("rs1", "1", 10, "CT")))
        with self.assertRaises(SourceFormatError):
            run([ann()], [], lookup(("rs1", "1", 10, "CT")))


if __name__ == "__main__":
    unittest.main()