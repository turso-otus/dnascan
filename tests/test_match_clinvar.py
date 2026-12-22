from __future__ import annotations

import unittest

from dnascan.db import Lookup
from dnascan.hits import SourceFormatError
from dnascan.match_clinvar import match_clinvar
from dnascan.parser import Genotype

COLS = [
    "#AlleleID", "Type", "Name", "GeneSymbol", "ClinicalSignificance", "LastEvaluated",
    "RS# (dbSNP)", "PhenotypeList", "Assembly", "Chromosome", "ReviewStatus", "VariationID",
    "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF",
]


def row(**kw):
    base = {
        "#AlleleID": "1", "Type": "single nucleotide variant", "Name": "NM_1(GENE1):c.1A>G",
        "GeneSymbol": "GENE1", "ClinicalSignificance": "Pathogenic",
        "LastEvaluated": "Jan 01, 2026", "RS# (dbSNP)": "111", "PhenotypeList": "Condition A",
        "Assembly": "GRCh37", "Chromosome": "1",
        "ReviewStatus": "criteria provided, single submitter", "VariationID": "5001",
        "PositionVCF": "100", "ReferenceAlleleVCF": "A", "AlternateAlleleVCF": "G",
    }
    base.update(kw)
    return "\t".join(base[c] for c in COLS) + "\n"


HEADER = "\t".join(COLS) + "\n"


def lookup(*genos, build=37):
    return Lookup.from_rows(build, [Genotype(*g) for g in genos])


def run(lines, lk):
    return list(match_clinvar([HEADER] + lines, lk))


class ClinvarTest(unittest.TestCase):
    def test_snv_matched_by_position_for_i_ids(self):
        hits = run([row()], lookup(("i5000", "1", 100, "AG")))
        self.assertEqual(len(hits), 1)
        h = hits[0]
        self.assertEqual(h.id, "clinvar:5001")
        self.assertEqual(h.source, "clinvar")
        self.assertEqual(h.category, "patogeeninen")
        self.assertEqual(h.title, "Condition A")
        self.assertEqual(h.gene, "GENE1")
        self.assertEqual(h.rsid, "rs111")
        self.assertEqual(h.genotype, "AG")
        self.assertEqual(h.copies, 1)
        self.assertEqual(h.url, "https://www.ncbi.nlm.nih.gov/clinvar/variation/5001/")
        self.assertEqual(
            h.tracked,
            {
                "significance": "Pathogenic",
                "review_status": "criteria provided, single submitter",
                "phenotypes": "Condition A",
            },
        )

    def test_no_hit_without_alt_allele(self):
        self.assertEqual(run([row()], lookup(("rs111", "1", 100, "AA"))), [])

    def test_counts_copies(self):
        self.assertEqual(run([row()], lookup(("rs111", "1", 100, "GG")))[0].copies, 2)
        self.assertEqual(run([row()], lookup(("rs111", "1", 100, "G")))[0].copies, 1)

    def test_grch38_rows_ignored(self):
        self.assertEqual(run([row(Assembly="GRCh38")], lookup(("rs111", "1", 100, "GG"))), [])

    def test_conflicting_not_reported(self):
        line = row(ClinicalSignificance="Conflicting classifications of pathogenicity")
        self.assertEqual(run([line], lookup(("rs111", "1", 100, "GG"))), [])

    def test_benign_not_reported(self):
        for sig in ("Benign", "Likely benign", "Uncertain significance", "not provided"):
            self.assertEqual(
                run([row(ClinicalSignificance=sig)], lookup(("rs111", "1", 100, "GG"))), [], sig
            )

    def test_categories(self):
        lk = lookup(("rs111", "1", 100, "GG"))
        cases = {
            "Pathogenic/Likely pathogenic": "patogeeninen",
            "Likely pathogenic": "patogeeninen",
            "Pathogenic; drug response": "patogeeninen",
            "drug response": "lääkevaste",
            "risk factor": "riskitekijä",
            "Benign; risk factor": "riskitekijä",
        }
        for sig, cat in cases.items():
            self.assertEqual(run([row(ClinicalSignificance=sig)], lk)[0].category, cat, sig)

    def test_star_mapping(self):
        lk = lookup(("rs111", "1", 100, "GG"))
        cases = {
            "practice guideline": 4,
            "reviewed by expert panel": 3,
            "criteria provided, multiple submitters, no conflicts": 2,
            "criteria provided, single submitter": 1,
            "no assertion criteria provided": 0,
        }
        for status, stars in cases.items():
            h = run([row(ReviewStatus=status)], lk)[0]
            self.assertEqual(h.evidence, stars, status)
            self.assertEqual(h.sort_key, float(stars))

    def test_deletion_uses_D(self):
        line = row(Type="Deletion", ReferenceAlleleVCF="ATC", AlternateAlleleVCF="A")
        hits = run([line], lookup(("rs111", "1", 555, "DI")))
        self.assertEqual(hits[0].copies, 1)
        self.assertTrue(hits[0].detail["indel"])
        self.assertEqual(run([line], lookup(("rs111", "1", 555, "II"))), [])

    def test_insertion_reported_for_heterozygous_only(self):
        line = row(Type="Insertion", ReferenceAlleleVCF="A", AlternateAlleleVCF="ATT")
        hits = run([line], lookup(("rs111", "1", 555, "DI")))
        self.assertEqual([h.copies for h in hits], [1])
        self.assertTrue(hits[0].detail["indel"])

    def test_homozygous_indel_genotypes_not_reported(self):
        # I/D only says "longer or shorter allele". II is the normal genotype at a
        # deletion probe, so a homozygous call can't be tied to a ClinVar record.
        deletion = row(Type="Deletion", ReferenceAlleleVCF="ATC", AlternateAlleleVCF="A")
        insertion = row(Type="Duplication", ReferenceAlleleVCF="A", AlternateAlleleVCF="ATT")
        for line in (deletion, insertion):
            for gt in ("II", "DD"):
                self.assertEqual(run([line], lookup(("rs111", "1", 555, gt))), [], gt)

    def test_indel_skipped_when_rsid_has_several_indel_records(self):
        deletion = row(Type="Deletion", ReferenceAlleleVCF="ATC", AlternateAlleleVCF="A")
        dup = row(Type="Duplication", ReferenceAlleleVCF="A", AlternateAlleleVCF="AT",
                  VariationID="5002", PhenotypeList="Other condition")
        self.assertEqual(run([deletion, dup], lookup(("rs111", "1", 555, "DI"))), [])
        # even a benign second record makes it unknowable which one the probe reads
        benign = row(Type="Deletion", ReferenceAlleleVCF="ATCG", AlternateAlleleVCF="A",
                     VariationID="5003", ClinicalSignificance="Benign")
        self.assertEqual(run([deletion, benign], lookup(("rs111", "1", 555, "DI"))), [])

    def test_header_only_file_is_a_format_error(self):
        with self.assertRaises(SourceFormatError):
            run([], lookup(("rs111", "1", 100, "AG")))

    def test_indel_ignored_when_genotype_is_bases(self):
        line = row(Type="Deletion", ReferenceAlleleVCF="ATC", AlternateAlleleVCF="A")
        self.assertEqual(run([line], lookup(("rs111", "1", 100, "AA"))), [])

    def test_rsid_fallback_when_build_not_37(self):
        hits = run([row()], lookup(("rs111", "1", 999999, "AG"), build=36))
        self.assertEqual(len(hits), 1)
        self.assertEqual(run([row()], lookup(("i5000", "1", 100, "AG"), build=36)), [])

    def test_same_variation_reported_once(self):
        hits = run([row(), row()], lookup(("rs111", "1", 100, "AG")))
        self.assertEqual(len(hits), 1)

    def test_missing_column_raises_source_format_error(self):
        with self.assertRaises(SourceFormatError) as ctx:
            list(match_clinvar(["#AlleleID\tType\n", "1\tx\n"], lookup(("rs1", "1", 1, "AA"))))
        self.assertIn("ClinVar", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
