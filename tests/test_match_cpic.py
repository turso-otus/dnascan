from __future__ import annotations

import copy
import unittest

from dnascan.db import Lookup
from dnascan.hits import SourceFormatError
from dnascan.match_cpic import call_genes, match_cpic
from dnascan.parser import Genotype


def dip(gene, name, result, priority="Abnormal/Priority/High Risk"):
    return {
        "genesymbol": gene, "diplotype": name, "generesult": result,
        "ehrpriority": priority, "lookupkey": {gene: result}, "totalactivityscore": "n/a",
    }


def rec(rid, lookupkey, drug="RxNorm:1", population="general", classification="Strong"):
    return {
        "id": rid, "guidelineid": 77, "drugid": drug, "population": population,
        "implications": {g: "Implication for " + g for g in lookupkey},
        "drugrecommendation": "Avoid drug", "classification": classification,
        "lookupkey": lookupkey, "comments": "n/a",
        "phenotypes": {},
    }


# GENEA: two SNP positions. *2 = first, *3 = second, *4 = both on one chromosome.
TABLES = {
    "allele_definition": [
        {"id": 1, "genesymbol": "GENEA", "name": "*1", "matchesreferencesequence": True, "structuralvariation": False},
        {"id": 2, "genesymbol": "GENEA", "name": "*2", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 3, "genesymbol": "GENEA", "name": "*3", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 4, "genesymbol": "GENEA", "name": "*4", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 20, "genesymbol": "GENEB", "name": "*1", "matchesreferencesequence": True, "structuralvariation": False},
        {"id": 21, "genesymbol": "GENEB", "name": "*9", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 30, "genesymbol": "GENEC", "name": "Reference", "matchesreferencesequence": True, "structuralvariation": False},
        {"id": 31, "genesymbol": "GENEC", "name": "*2", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 40, "genesymbol": "GENEX", "name": "B (reference)", "matchesreferencesequence": True, "structuralvariation": False},
        {"id": 41, "genesymbol": "GENEX", "name": "Lages", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 50, "genesymbol": "HLA-X", "name": "*57:01", "matchesreferencesequence": False, "structuralvariation": False},
    ],
    "sequence_location": [
        {"id": 100, "genesymbol": "GENEA", "chromosomelocation": "g.100A>G", "dbsnpid": "rs10"},
        {"id": 200, "genesymbol": "GENEA", "chromosomelocation": "g.200C>T", "dbsnpid": "rs20"},
        {"id": 300, "genesymbol": "GENEB", "chromosomelocation": "g.300A>G", "dbsnpid": "rs30"},
        {"id": 400, "genesymbol": "GENEB", "chromosomelocation": "g.400C>T", "dbsnpid": "rs40"},
        {"id": 500, "genesymbol": "GENEC", "chromosomelocation": "g.500del", "dbsnpid": "rs50"},
        {"id": 600, "genesymbol": "GENEX", "chromosomelocation": "g.600G>A", "dbsnpid": "rs60"},
    ],
    "allele_location_value": [
        {"alleledefinitionid": 2, "locationid": 100, "variantallele": "G"},
        {"alleledefinitionid": 3, "locationid": 200, "variantallele": "T"},
        {"alleledefinitionid": 4, "locationid": 100, "variantallele": "G"},
        {"alleledefinitionid": 4, "locationid": 200, "variantallele": "T"},
        {"alleledefinitionid": 21, "locationid": 300, "variantallele": "R"},
        {"alleledefinitionid": 21, "locationid": 400, "variantallele": "T"},
        {"alleledefinitionid": 30, "locationid": 500, "variantallele": "A"},
        {"alleledefinitionid": 31, "locationid": 500, "variantallele": "delA"},
        {"alleledefinitionid": 41, "locationid": 600, "variantallele": "A"},
    ],
    "diplotype": [
        dip("GENEA", "*1/*1", "Normal Metabolizer", "Normal/Routine/Low Risk"),
        dip("GENEA", "*1/*2", "Intermediate Metabolizer"),
        dip("GENEA", "*2/*2", "Poor Metabolizer"),
        dip("GENEA", "*1/*3", "Intermediate Metabolizer"),
        dip("GENEA", "*1/*4", "Intermediate Metabolizer"),
        dip("GENEA", "*2/*3", "Poor Metabolizer"),
        dip("GENEB", "*1/*1", "Normal Metabolizer", "Normal/Routine/Low Risk"),
        dip("GENEB", "*1/*9", "Intermediate Metabolizer"),
        dip("GENEC", "Reference/Reference", "Normal", "Normal Risk"),
        dip("GENEC", "*2/Reference", "Reduced"),
        dip("GENEX", "B (reference)", "Normal", "Normal Risk"),
        dip("GENEX", "Lages", "Deficient"),
    ],
    "recommendation": [
        rec(900, {"GENEA": "Poor Metabolizer"}),
        rec(901, {"GENEA": "Normal Metabolizer"}),
        rec(902, {"GENEA": "Poor Metabolizer", "HLA-X": "No Result"}, drug="RxNorm:2"),
        rec(903, {"GENEA": "Poor Metabolizer", "HLA-X": "*57:01 positive"}, drug="RxNorm:2"),
        rec(904, {"HLA-X": "No Result"}, drug="RxNorm:3"),
    ],
    "drug": [
        {"drugid": "RxNorm:1", "name": "drugone"},
        {"drugid": "RxNorm:2", "name": "drugtwo"},
        {"drugid": "RxNorm:3", "name": "drugthree"},
    ],
    "guideline": [{"id": 77, "name": "GENEA and drugs", "url": "https://example.org/guideline/77"}],
}


def lookup(*genos):
    return Lookup.from_rows(37, [Genotype(*g) for g in genos])


def call(gene, lk, tables=TABLES):
    return {c.gene: c for c in call_genes(tables, lk)}[gene]


def stacking_tables(extra_alleles=()):
    """GENED lists one allele per variant, the way CPIC does for DPYD: c.85 and c.1627
    are harmless, c.1905 is not. Variants of this kind can share a chromosome."""
    tables = copy.deepcopy(TABLES)
    tables["allele_definition"] += [
        {"id": 60, "genesymbol": "GENED", "name": "Reference", "matchesreferencesequence": True, "structuralvariation": False},
        {"id": 61, "genesymbol": "GENED", "name": "c.85", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 62, "genesymbol": "GENED", "name": "c.1627", "matchesreferencesequence": False, "structuralvariation": False},
    ] + [
        {"id": aid, "genesymbol": "GENED", "name": name, "matchesreferencesequence": False, "structuralvariation": False}
        for aid, name, _ in extra_alleles
    ]
    tables["sequence_location"] += [
        {"id": 700, "genesymbol": "GENED", "chromosomelocation": "g.700A>G", "dbsnpid": "rs70"},
        {"id": 800, "genesymbol": "GENED", "chromosomelocation": "g.800C>T", "dbsnpid": "rs80"},
        {"id": 900, "genesymbol": "GENED", "chromosomelocation": "g.900G>A", "dbsnpid": "rs90"},
        {"id": 1000, "genesymbol": "GENED", "chromosomelocation": "g.1000T>C", "dbsnpid": "rs100"},
    ]
    tables["allele_location_value"] += [
        {"alleledefinitionid": 61, "locationid": 700, "variantallele": "G"},
        {"alleledefinitionid": 62, "locationid": 800, "variantallele": "T"},
    ] + [
        {"alleledefinitionid": aid, "locationid": loc, "variantallele": base}
        for aid, _, defining in extra_alleles for loc, base in defining
    ]
    tables["diplotype"] += [
        dip("GENED", "Reference/Reference", "Normal Metabolizer", "Normal/Routine/Low Risk"),
        dip("GENED", "c.85/c.1627", "Normal Metabolizer", "Normal/Routine/Low Risk"),
    ]
    tables["recommendation"] = [rec(950, {"GENED": "Normal Metabolizer"})]
    return tables


NO_FUNCTION = (63, "c.1905", [(900, "A")])


class GeneCallTest(unittest.TestCase):
    def test_reference_call_when_no_variants(self):
        c = call("GENEA", lookup(("rs10", "1", 100, "AA"), ("rs20", "1", 200, "CC")))
        self.assertEqual(c.diplotypes, ["*1/*1"])
        self.assertEqual(c.phenotype, "Normal Metabolizer")
        self.assertEqual(c.lookup_value, "Normal Metabolizer")
        self.assertEqual(c.status, "arvioitu")
        self.assertEqual((c.covered, c.total), (2, 2))
        self.assertIs(c.actionable, False)

    def test_heterozygous_variant_called(self):
        c = call("GENEA", lookup(("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CC")))
        self.assertEqual(c.diplotypes, ["*1/*2"])
        self.assertEqual(c.phenotype, "Intermediate Metabolizer")
        self.assertIs(c.actionable, True)

    def test_homozygous_variant_called(self):
        c = call("GENEA", lookup(("rs10", "1", 100, "GG"), ("rs20", "1", 200, "CC")))
        self.assertEqual(c.diplotypes, ["*2/*2"])
        self.assertEqual(c.phenotype, "Poor Metabolizer")

    def test_reference_call_with_unmeasured_positions_is_only_a_presumption(self):
        # rs20 is missing, so *3 can't be ruled out: "normal" is an assumption
        c = call("GENEA", lookup(("rs10", "1", 100, "AA")))
        self.assertEqual(c.diplotypes, ["*1/*1"])
        self.assertEqual(c.status, "oletus")
        self.assertEqual(c.basis, "presumed")
        self.assertEqual((c.covered, c.total), (1, 2))
        self.assertEqual(c.not_excluded, ["*3"])
        self.assertTrue(any("*3" in n for n in c.notes), c.notes)

    def test_prefers_alleles_needing_no_unmeasured_variants(self):
        # rs20 is not on the chip: *4 would need an unseen variant there, *2 would not
        c = call("GENEA", lookup(("rs10", "1", 100, "GG")))
        self.assertEqual(c.diplotypes, ["*2/*2"])
        self.assertEqual(c.status, "osittainen")
        self.assertEqual(c.basis, "observed")
        # *3's own variant sits at rs20 too, so it is as unchecked as *4
        self.assertEqual(c.not_excluded, ["*3", "*4"])

    def test_blank_value_means_same_as_reference_allele(self):
        # the reference allele itself carries a wobble code at a position
        tables = copy.deepcopy(TABLES)
        tables["allele_location_value"].append(
            {"alleledefinitionid": 20, "locationid": 300, "variantallele": "R"}
        )
        tables["allele_definition"].append(
            {"id": 22, "genesymbol": "GENEB", "name": "*7", "matchesreferencesequence": False, "structuralvariation": False}
        )
        tables["allele_location_value"].append(
            {"alleledefinitionid": 22, "locationid": 400, "variantallele": "T"}
        )
        tables["diplotype"].append(dip("GENEB", "*7/*7", "Poor Metabolizer"))
        c = call("GENEB", lookup(("rs30", "1", 300, "GG"), ("rs40", "1", 400, "TT")), tables)
        self.assertIn("*7/*7", c.diplotypes)

    def test_wobble_at_unmeasured_position_is_not_an_assumption(self):
        # *9 allows A or G at rs30, which includes the reference base, so missing
        # rs30 does not mean the call assumes an unseen variant
        c = call("GENEB", lookup(("rs40", "1", 400, "CT")))
        self.assertEqual(c.diplotypes, ["*1/*9"])
        self.assertFalse(any("olettaa" in n for n in c.notes), c.notes)

    def test_combined_alleles_stay_callable_in_genes_without_structural_variants(self):
        # UGT1A1 "*80+*28" is two small variants on one chromosome, not a gene copy
        tables = copy.deepcopy(TABLES)
        tables["allele_definition"].append(
            {"id": 6, "genesymbol": "GENEA", "name": "*80+*28", "matchesreferencesequence": False, "structuralvariation": False}
        )
        tables["allele_location_value"].append(
            {"alleledefinitionid": 6, "locationid": 200, "variantallele": "T"}
        )
        tables["allele_location_value"] = [
            v for v in tables["allele_location_value"] if v["alleledefinitionid"] not in (3, 4)
        ]
        c = call("GENEA", lookup(("rs10", "1", 100, "AA"), ("rs20", "1", 200, "CT")), tables)
        self.assertIn("*1/*80+*28", c.diplotypes)
        self.assertFalse(any("monistumista" in n for n in c.notes), c.notes)

    def test_tandem_alleles_are_treated_as_structural(self):
        tables = copy.deepcopy(TABLES)
        tables["allele_definition"].append(
            {"id": 7, "genesymbol": "GENEA", "name": "*5", "matchesreferencesequence": False, "structuralvariation": True}
        )
        tables["allele_definition"].append(
            {"id": 6, "genesymbol": "GENEA", "name": "*68+*4", "matchesreferencesequence": False, "structuralvariation": False}
        )
        tables["allele_location_value"].append(
            {"alleledefinitionid": 6, "locationid": 100, "variantallele": "G"}
        )
        c = call("GENEA", lookup(("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CC")), tables)
        self.assertEqual(c.diplotypes, ["*1/*2"])
        self.assertEqual(c.status, "osittainen")
        self.assertTrue(any("monistumista" in n for n in c.notes), c.notes)

    def test_plus_sign_in_hgvs_name_is_not_structural(self):
        # DPYD's most important allele is named "c.1905+1G>A (*2A)"
        tables = copy.deepcopy(TABLES)
        for a in tables["allele_definition"]:
            if a["genesymbol"] == "GENEA" and a["name"] == "*2":
                a["name"] = "c.1905+1G>A (*2A)"
        tables["diplotype"].append(dip("GENEA", "*1/c.1905+1G>A (*2A)", "Intermediate Metabolizer"))
        c = call("GENEA", lookup(("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CC")), tables)
        self.assertEqual(c.diplotypes, ["*1/c.1905+1G>A (*2A)"])
        self.assertEqual(c.status, "arvioitu")

    def test_copy_number_alleles_are_structural(self):
        for name in ("*1x2", "*2xN", "*1≥3"):
            tables = copy.deepcopy(TABLES)
            tables["allele_definition"].append(
                {"id": 6, "genesymbol": "GENEA", "name": name, "matchesreferencesequence": False, "structuralvariation": False}
            )
            c = call("GENEA", lookup(("rs10", "1", 100, "AA"), ("rs20", "1", 200, "CC")), tables)
            self.assertEqual(c.diplotypes, ["*1/*1"], name)
            self.assertEqual(c.status, "oletus", name)

    def test_reference_call_in_gene_with_structural_alleles_is_a_presumption(self):
        tables = copy.deepcopy(TABLES)
        tables["allele_definition"].append(
            {"id": 5, "genesymbol": "GENEA", "name": "*5", "matchesreferencesequence": False, "structuralvariation": True}
        )
        c = call("GENEA", lookup(("rs10", "1", 100, "AA"), ("rs20", "1", 200, "CC")), tables)
        self.assertEqual(c.diplotypes, ["*1/*1"])
        self.assertEqual(c.status, "oletus")
        self.assertTrue(any("monistumista" in n for n in c.notes), c.notes)

    def test_observed_variant_in_gene_with_structural_alleles_is_partial(self):
        tables = copy.deepcopy(TABLES)
        tables["allele_definition"].append(
            {"id": 5, "genesymbol": "GENEA", "name": "*5", "matchesreferencesequence": False, "structuralvariation": True}
        )
        c = call("GENEA", lookup(("rs10", "1", 100, "GG"), ("rs20", "1", 200, "CC")), tables)
        self.assertEqual(c.diplotypes, ["*2/*2"])
        self.assertEqual(c.status, "osittainen")
        self.assertEqual(c.basis, "observed")

    def test_confirmed_basis_when_every_explanation_agrees(self):
        c = call("GENEA", lookup(("rs10", "1", 100, "AA"), ("rs20", "1", 200, "CC")))
        self.assertEqual((c.status, c.basis, c.not_excluded), ("arvioitu", "confirmed", []))

    def test_extra_variant_allele_is_not_assumed_when_one_allele_explains_the_data(self):
        # *9 may or may not carry G at rs30 (wobble). *1/*9 explains AG + CT on its own,
        # so *8/*9, which adds a second variant allele, is only "not excluded".
        tables = copy.deepcopy(TABLES)
        tables["allele_definition"].append(
            {"id": 23, "genesymbol": "GENEB", "name": "*8", "matchesreferencesequence": False, "structuralvariation": False}
        )
        tables["allele_location_value"].append(
            {"alleledefinitionid": 23, "locationid": 300, "variantallele": "G"}
        )
        tables["diplotype"].append(dip("GENEB", "*8/*9", "Poor Metabolizer"))
        c = call("GENEB", lookup(("rs30", "1", 300, "AG"), ("rs40", "1", 400, "CT")), tables)
        self.assertEqual(c.diplotypes, ["*1/*9"])
        self.assertEqual(c.basis, "observed")
        self.assertEqual(c.not_excluded, ["*8"])

    def test_allele_without_any_definition_is_not_treated_as_reference(self):
        # CPIC lists NUDT15 *2 with no defining positions at all
        tables = copy.deepcopy(TABLES)
        tables["allele_definition"].append(
            {"id": 24, "genesymbol": "GENEB", "name": "*2", "matchesreferencesequence": False, "structuralvariation": False}
        )
        tables["diplotype"] += [dip("GENEB", "*1/*2", "Intermediate Metabolizer"), dip("GENEB", "*2/*2", "Poor Metabolizer")]
        c = call("GENEB", lookup(("rs30", "1", 300, "AA"), ("rs40", "1", 400, "CC")), tables)
        self.assertEqual(c.diplotypes, ["*1/*1"])
        self.assertEqual(c.status, "oletus")
        self.assertIn("*2", c.not_excluded)

    def test_two_called_alleles_do_not_rule_out_an_allele_at_an_unmeasured_position(self):
        # one harmless variant on each chromosome, and rs90 is not on the chip: the
        # harmful variant there could sit next to either of them
        tables = stacking_tables([NO_FUNCTION])
        c = call("GENED", lookup(("rs70", "1", 700, "AG"), ("rs80", "1", 800, "CT"), ("rs100", "1", 1000, "TT")), tables)
        self.assertEqual(c.diplotypes, ["c.85/c.1627"])
        self.assertEqual((c.status, c.basis), ("osittainen", "observed"))
        self.assertEqual(c.not_excluded, ["c.1905"])
        self.assertTrue(any("c.1905" in n for n in c.notes), c.notes)

    def test_two_called_alleles_are_confirmed_when_every_other_allele_was_measured(self):
        tables = stacking_tables([NO_FUNCTION])
        c = call("GENED", lookup(
            ("rs70", "1", 700, "AG"), ("rs80", "1", 800, "CT"), ("rs90", "1", 900, "GG"), ("rs100", "1", 1000, "TT"),
        ), tables)
        self.assertEqual((c.status, c.basis, c.not_excluded), ("arvioitu", "confirmed", []))

    def test_allele_is_ruled_out_by_one_measured_defining_position(self):
        # the allele needs variants at rs90 and rs100; rs100 was measured without it
        tables = stacking_tables([(64, "combo", [(900, "A"), (1000, "C")])])
        c = call("GENED", lookup(("rs70", "1", 700, "AG"), ("rs80", "1", 800, "CT"), ("rs100", "1", 1000, "TT")), tables)
        self.assertEqual((c.status, c.basis, c.not_excluded), ("arvioitu", "confirmed", []))

    def test_allele_stays_possible_when_its_measured_defining_position_shows_the_variant(self):
        # "combo" needs variants at rs90 and rs100. rs100 shows one, rs90 is not on the chip.
        tables = stacking_tables([
            (64, "combo", [(900, "A"), (1000, "C")]),
            (65, "double", [(800, "T"), (1000, "C")]),
        ])
        c = call("GENED", lookup(("rs70", "1", 700, "AG"), ("rs80", "1", 800, "CT"), ("rs100", "1", 1000, "CT")), tables)
        self.assertEqual(c.diplotypes, ["c.85/double"])
        self.assertEqual(c.basis, "observed")
        self.assertEqual(c.not_excluded, ["combo"])

    def test_diplotypes_are_listed_in_stable_order(self):
        tables = copy.deepcopy(TABLES)
        tables["allele_definition"].reverse()
        c = call("GENEA", lookup(("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CT")), tables)
        self.assertEqual(c.diplotypes, ["*1/*4", "*2/*3"])

    def test_gene_without_locations_not_assessable(self):
        c = call("HLA-X", lookup(("rs10", "1", 100, "AA")))
        self.assertEqual(c.status, "ei arvioitavissa")
        self.assertEqual(c.diplotypes, [])
        self.assertIsNone(c.lookup_value)

    def test_gene_not_on_chip_not_assessable(self):
        c = call("GENEA", lookup(("rs999", "1", 100, "AA")))
        self.assertEqual(c.status, "ei arvioitavissa")
        self.assertEqual((c.covered, c.total), (0, 2))

    def test_phase_ambiguity_with_different_phenotypes_is_unclear(self):
        c = call("GENEA", lookup(("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CT")))
        self.assertEqual(c.status, "epäselvä")
        self.assertIsNone(c.lookup_value)
        self.assertEqual(sorted(c.diplotypes), ["*1/*4", "*2/*3"])
        self.assertEqual(
            sorted((a["diplotype"], a["phenotype"]) for a in c.alternatives),
            [("*1/*4", "Intermediate Metabolizer"), ("*2/*3", "Poor Metabolizer")],
        )

    def test_phase_ambiguity_with_same_phenotype_is_called(self):
        tables = copy.deepcopy(TABLES)
        for d in tables["diplotype"]:
            if d["diplotype"] == "*2/*3":
                d["generesult"] = "Intermediate Metabolizer"
                d["lookupkey"] = {"GENEA": "Intermediate Metabolizer"}
        c = call("GENEA", lookup(("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CT")), tables)
        self.assertEqual(c.status, "arvioitu")
        self.assertEqual(c.lookup_value, "Intermediate Metabolizer")
        self.assertEqual(sorted(c.diplotypes), ["*1/*4", "*2/*3"])

    def test_unexplained_genotype_not_interpretable(self):
        c = call("GENEA", lookup(("rs10", "1", 100, "CC"), ("rs20", "1", 200, "CC")))
        self.assertEqual(c.status, "ei tulkittavissa")
        self.assertIsNone(c.lookup_value)

    def test_iupac_wobble_matches(self):
        c = call("GENEB", lookup(("rs30", "1", 300, "AA"), ("rs40", "1", 400, "CT")))
        self.assertEqual(c.diplotypes, ["*1/*9"])
        c = call("GENEB", lookup(("rs30", "1", 300, "AG"), ("rs40", "1", 400, "CT")))
        self.assertEqual(c.diplotypes, ["*1/*9"])

    def test_deletion_position_uses_D(self):
        c = call("GENEC", lookup(("rs50", "1", 500, "DI")))
        self.assertEqual(c.diplotypes, ["*2/Reference"])
        self.assertEqual(c.phenotype, "Reduced")
        c = call("GENEC", lookup(("rs50", "1", 500, "II")))
        self.assertEqual(c.diplotypes, ["Reference/Reference"])

    def test_deletion_position_uncovered_when_genotype_is_bases(self):
        c = call("GENEC", lookup(("rs50", "1", 500, "AA")))
        self.assertEqual(c.status, "ei arvioitavissa")

    def test_hemizygous_single_allele(self):
        c = call("GENEX", lookup(("rs60", "X", 600, "A")))
        self.assertEqual(c.diplotypes, ["Lages"])
        self.assertEqual(c.phenotype, "Deficient")
        c = call("GENEX", lookup(("rs60", "X", 600, "G")))
        self.assertEqual(c.diplotypes, ["B (reference)"])

    def test_gene_without_phenotype_table_still_reports_diplotype(self):
        tables = copy.deepcopy(TABLES)
        tables["diplotype"] = [d for d in tables["diplotype"] if d["genesymbol"] != "GENEB"]
        c = call("GENEB", lookup(("rs30", "1", 300, "AA"), ("rs40", "1", 400, "CC")), tables)
        self.assertEqual(c.diplotypes, ["*1/*1"])
        self.assertIsNone(c.phenotype)
        self.assertIsNone(c.lookup_value)
        self.assertEqual(c.status, "arvioitu")


class RecommendationTest(unittest.TestCase):
    POOR = lookup(("rs10", "1", 100, "GG"), ("rs20", "1", 200, "CC"))

    def test_recommendation_matched_by_lookupkey(self):
        hits, calls = match_cpic(TABLES, self.POOR)
        by_title = {h.title: h for h in hits}
        h = by_title["drugone"]
        self.assertTrue(h.id.startswith("cpic:"))
        self.assertEqual(h.source, "cpic")
        self.assertEqual(h.category, "GENEA")
        self.assertEqual(h.gene, "GENEA")
        self.assertEqual(h.genotype, "GENEA *2/*2")
        self.assertEqual(h.summary, "Avoid drug")
        self.assertEqual(h.evidence, 4)
        self.assertEqual(h.evidence_label, "CPIC: Strong")
        self.assertEqual(h.sort_key, 14.0)
        self.assertEqual(h.url, "https://example.org/guideline/77")
        self.assertEqual(
            h.tracked,
            {
                "diplotype": "GENEA *2/*2",
                "phenotype": {"GENEA": "Poor Metabolizer"},
                "implications": "GENEA: Implication for GENEA",
                "recommendation": "Avoid drug",
                "classification": "Strong",
            },
        )
        self.assertIs(h.detail["actionable"], True)
        self.assertIs(h.detail["uncertain"], False)
        self.assertEqual({c.gene for c in calls}, {"GENEA", "GENEB", "GENEC", "GENEX", "HLA-X"})

    def test_normal_result_is_not_actionable_and_sorts_lower(self):
        hits, _ = match_cpic(TABLES, lookup(("rs10", "1", 100, "AA"), ("rs20", "1", 200, "CC")))
        h = {h.title: h for h in hits}["drugone"]
        self.assertIs(h.detail["actionable"], False)
        self.assertEqual(h.sort_key, 4.0)

    def test_presumed_call_yields_no_recommendation(self):
        # nothing seen at the one measured position; rec 901 ("normal") must not appear
        hits, calls = match_cpic(TABLES, lookup(("rs10", "1", 100, "AA")))
        self.assertEqual(hits, [])
        self.assertEqual({c.gene: c for c in calls}["GENEA"].status, "oletus")

    def test_no_normal_recommendation_when_an_unmeasured_allele_could_share_a_chromosome(self):
        tables = stacking_tables([NO_FUNCTION])
        measured = [("rs70", "1", 700, "AG"), ("rs80", "1", 800, "CT"), ("rs100", "1", 1000, "TT")]
        hits, _ = match_cpic(tables, lookup(*measured))
        self.assertEqual(hits, [])
        hits, _ = match_cpic(tables, lookup(("rs90", "1", 900, "GG"), *measured))
        self.assertEqual([h.title for h in hits], ["drugone"])

    def test_normal_result_is_not_recommended_when_the_other_gene_is_unknown(self):
        tables = copy.deepcopy(TABLES)
        tables["recommendation"] = [
            rec(905, {"GENEA": "Normal Metabolizer", "HLA-X": "No Result"}, drug="RxNorm:2")
        ]
        hits, _ = match_cpic(tables, lookup(("rs10", "1", 100, "AA"), ("rs20", "1", 200, "CC")))
        self.assertEqual(hits, [])

    def test_unclear_gene_blocks_two_gene_recommendation_unless_other_is_abnormal(self):
        tables = copy.deepcopy(TABLES)
        tables["recommendation"] = [
            rec(906, {"GENEB": "Normal Metabolizer", "GENEA": "No Result"}),
            rec(907, {"GENEB": "Intermediate Metabolizer", "GENEA": "No Result"}),
        ]
        unclear_a = [("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CT")]
        hits, _ = match_cpic(tables, lookup(*unclear_a, ("rs30", "1", 300, "AA"), ("rs40", "1", 400, "CC")))
        self.assertEqual(hits, [])
        hits, _ = match_cpic(tables, lookup(*unclear_a, ("rs30", "1", 300, "AA"), ("rs40", "1", 400, "CT")))
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0].detail["missing_genes"], ["GENEA"])
        self.assertIs(hits[0].detail["uncertain"], True)

    def test_indeterminate_priority_is_neither_normal_nor_abnormal(self):
        tables = copy.deepcopy(TABLES)
        for d in tables["diplotype"]:
            if d["diplotype"] == "*2/*2":
                d["ehrpriority"] = "none"
        hits, calls = match_cpic(tables, self.POOR)
        self.assertIsNone({c.gene: c for c in calls}["GENEA"].actionable)
        h = {h.title: h for h in hits}["drugone"]
        self.assertIsNone(h.detail["actionable"])
        self.assertEqual(h.sort_key, 4.0)

    def test_empty_table_is_a_format_error(self):
        tables = copy.deepcopy(TABLES)
        tables["recommendation"] = []
        with self.assertRaises(SourceFormatError):
            match_cpic(tables, self.POOR)

    def test_multigene_recommendation_uses_no_result(self):
        hits, _ = match_cpic(TABLES, self.POOR)
        two = [h for h in hits if h.title == "drugtwo"]
        self.assertEqual(len(two), 1)
        self.assertEqual(two[0].category, "GENEA + HLA-X")
        self.assertEqual(two[0].genotype, "GENEA *2/*2")
        self.assertIs(two[0].detail["uncertain"], True)
        self.assertEqual(two[0].detail["missing_genes"], ["HLA-X"])

    def test_all_no_result_recommendations_skipped(self):
        hits, _ = match_cpic(TABLES, self.POOR)
        self.assertNotIn("drugthree", [h.title for h in hits])

    def test_no_recommendation_when_unclear(self):
        hits, calls = match_cpic(
            TABLES, lookup(("rs10", "1", 100, "AG"), ("rs20", "1", 200, "CT"))
        )
        self.assertEqual(hits, [])
        self.assertEqual({c.gene: c for c in calls}["GENEA"].status, "epäselvä")

    def test_partial_call_marks_recommendation_uncertain(self):
        hits, calls = match_cpic(TABLES, lookup(("rs10", "1", 100, "GG")))
        h = {h.title: h for h in hits}["drugone"]
        self.assertIs(h.detail["uncertain"], True)
        self.assertEqual({c.gene: c for c in calls}["GENEA"].status, "osittainen")

    def test_classification_mapping(self):
        for label, score in (("Strong", 4), ("Moderate", 3), ("Optional", 2), ("No Recommendation", 1), ("n/a", 1)):
            tables = copy.deepcopy(TABLES)
            tables["recommendation"] = [rec(900, {"GENEA": "Poor Metabolizer"}, classification=label)]
            hits, _ = match_cpic(tables, self.POOR)
            self.assertEqual(hits[0].evidence, score, label)

    def test_same_drug_different_population_are_separate_hits(self):
        tables = copy.deepcopy(TABLES)
        tables["recommendation"] = [
            rec(900, {"GENEA": "Poor Metabolizer"}, population="adults"),
            rec(901, {"GENEA": "Poor Metabolizer"}, population="pediatrics"),
        ]
        hits, _ = match_cpic(tables, self.POOR)
        self.assertEqual(len({h.id for h in hits}), 2)
        self.assertEqual(sorted(h.detail["population"] for h in hits), ["adults", "pediatrics"])

    def test_missing_table_raises_source_format_error(self):
        tables = {k: v for k, v in TABLES.items() if k != "diplotype"}
        with self.assertRaises(SourceFormatError) as ctx:
            match_cpic(tables, self.POOR)
        self.assertIn("CPIC", str(ctx.exception))

    def test_missing_field_raises_source_format_error(self):
        tables = copy.deepcopy(TABLES)
        for row in tables["sequence_location"]:
            del row["dbsnpid"]
        with self.assertRaises(SourceFormatError):
            match_cpic(tables, self.POOR)


if __name__ == "__main__":
    unittest.main()
