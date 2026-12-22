from __future__ import annotations

import unittest

from dnascan.explain import explain as explain_any
from dnascan.explain_en import explain


def gwas(effect="1.12", ci="[1.05-1.19]", copies=1, evidence=1, category="asthma", allele="T",
         p="p = 2E-9", title=None):
    return {
        "source": "gwas", "title": category if title is None else title, "category": category,
        "rsid": "rs1", "gene": "GENE", "genotype": "CT", "copies": copies, "evidence": evidence,
        "evidence_label": p, "summary": "",
        "detail": {"effect": effect, "ci": ci, "risk_allele": allele},
    }


def clinvar(category="patogeeninen", copies=1, significance="Pathogenic", review="reviewed by expert panel",
            stars=3):
    return {
        "source": "clinvar", "title": "Example condition", "category": category, "copies": copies,
        "evidence": stars, "detail": {"tracked": {"significance": significance, "review_status": review,
                                                  "phenotypes": "Example condition"}},
    }


def pgx(level="1A", category="Efficacy;Dosage", phenotypes="Hypertension"):
    return {
        "source": "pgx", "title": "exampledrug", "category": category, "rsid": "rs1", "genotype": "CT",
        "detail": {"phenotypes": phenotypes, "tracked": {"level": level}},
    }


def cpic(actionable=True, phenotype=None, classification="Strong"):
    return {
        "source": "cpic", "title": "exampledrug", "category": "GENEA",
        "detail": {"actionable": actionable,
                   "tracked": {"phenotype": {"GENEA": "Poor Metabolizer"} if phenotype is None else phenotype,
                               "classification": classification}},
    }


class GwasTest(unittest.TestCase):
    def test_a_small_odds_ratio_is_given_as_a_rough_percentage(self):
        ex = explain(gwas())
        self.assertEqual(
            ex["sentence"],
            "You have one copy of allele T. In the study this allele was associated with a higher likelihood "
            "of «asthma»: odds ratio 1.12 per copy, roughly 12% higher.",
        )
        self.assertEqual((ex["effect"]["level"], ex["effect"]["label"], ex["effect"]["direction"]),
                         (2, "small", "up"))
        self.assertEqual(ex["effect"]["help"], "Odds ratio 1.12 per copy of the allele.")
        self.assertIsNone(ex["title_fi"])

    def test_numbers_use_a_decimal_point(self):
        self.assertIn("odds ratio 0.946 per copy", explain(gwas(effect="0.946", ci="[0.93-0.97]"))["sentence"])

    def test_a_large_odds_ratio_is_an_upper_bound(self):
        up = explain(gwas(effect="3.2", ci="[2.5-4.1]", copies=2))
        self.assertIn("You have two copies of allele T.", up["sentence"])
        self.assertIn("at most about 3.2 times the likelihood.", up["sentence"])
        self.assertEqual(up["effect"]["label"], "large")
        down = explain(gwas(effect="0.5", ci="[0.4-0.6]"))
        self.assertIn("a lower likelihood of «asthma»", down["sentence"])
        self.assertIn("at most about a 50% lower likelihood.", down["sentence"])

    def test_an_odds_ratio_of_one_has_no_direction(self):
        ex = explain(gwas(effect="1", ci="[0.9-1.1]"))
        self.assertIn("the odds ratio is about 1", ex["sentence"])
        self.assertEqual((ex["effect"]["level"], ex["effect"]["direction"]), (1, None))

    def test_a_beta_in_standard_deviations_is_graded(self):
        ex = explain(gwas(effect="0.3", ci="[0.2-0.4] SD increase", category="body height"))
        self.assertIn("a higher value for «body height»: a change of 0.3 standard deviations per copy.",
                      ex["sentence"])
        self.assertEqual(ex["effect"]["label"], "moderate")

    def test_a_beta_in_another_unit_is_shown_but_not_graded(self):
        ex = explain(gwas(effect="0.023", ci="[0.015-0.031] kg/m2 decrease", category="body mass index"))
        self.assertIn("a lower value for «body mass index»: a change of 0.023 kg/m2 per copy.", ex["sentence"])
        self.assertEqual((ex["effect"]["level"], ex["effect"]["label"]), (None, "cannot be graded"))
        self.assertIn("The unit differs from study to study", ex["effect"]["help"])

    def test_a_beta_without_a_unit_says_so(self):
        ex = explain(gwas(effect="0.094", ci="[0.061-0.127] unit decrease"))
        self.assertIn("a lower value or likelihood for «asthma»", ex["sentence"])
        self.assertIn("units (the source does not give the unit)", ex["sentence"])

    def test_a_z_score_gives_a_direction_but_no_size(self):
        ex = explain(gwas(effect="5.2", ci="z score increase"))
        self.assertIn("The source gives only a z-score of 5.2.", ex["sentence"])
        self.assertEqual((ex["effect"]["level"], ex["effect"]["direction"]), (None, "up"))

    def test_nothing_is_guessed_when_the_source_does_not_say(self):
        ex = explain(gwas(effect="", ci=""))
        self.assertIn("The source gives neither the direction nor the size of the effect.", ex["sentence"])
        self.assertEqual((ex["effect"]["label"], ex["effect"]["direction"]), ("unknown", None))
        ex = explain(gwas(effect="1.4", ci=""))
        self.assertIn("without a confidence interval. It is probably an odds ratio", ex["sentence"])
        self.assertIsNone(ex["effect"]["direction"])
        ex = explain(gwas(effect="0.4", ci="NR"))
        self.assertIn("a value of 0.4 but does not say what it measures", ex["sentence"])

    def test_the_topic_is_added_when_the_reported_name_is_narrower(self):
        ex = explain(gwas(category="chronic hepatitis C virus infection",
                          title="Response to treatment in hepatitis C"))
        self.assertIn("«Response to treatment in hepatitis C» (topic: chronic hepatitis C virus infection)",
                      ex["sentence"])
        self.assertIn("«Asthma»", explain(gwas(title="Asthma"))["sentence"])

    def test_an_unknown_number_of_copies(self):
        self.assertIn("You have the study's effect allele T.", explain(gwas(copies=None))["sentence"])
        self.assertIn("You have one copy of the study's effect allele.", explain(gwas(allele=""))["sentence"])

    def test_certainty(self):
        ex = explain(gwas(evidence=3))
        self.assertEqual(ex["certainty"]["label"], "very strong")
        self.assertTrue(ex["certainty"]["help"].startswith("p = 2E-9. The smaller the p-value"))


class ClinvarTest(unittest.TestCase):
    def test_one_pathogenic_copy_may_be_carrier_status(self):
        ex = explain(clinvar())
        self.assertEqual(
            ex["sentence"],
            "ClinVar's classification for this variant: Pathogenic. You have one copy. If the condition is "
            "inherited recessively, one copy means you are a carrier; it does not mean you have the condition.",
        )
        self.assertEqual(ex["certainty"]["label"], "reviewed by expert panel")
        self.assertIn("ClinVar review status 3/4.", ex["certainty"]["help"])
        self.assertIsNone(ex["effect"])

    def test_two_pathogenic_copies(self):
        self.assertIn("You have two copies. Look at the review status", explain(clinvar(copies=2))["sentence"])

    def test_drug_response_and_risk_factor(self):
        self.assertIn("It is not a disease.",
                      explain(clinvar(category="lääkevaste", significance="drug response"))["sentence"])
        ex = explain(clinvar(category="riskitekijä", significance="risk factor"))
        self.assertIn("You have one copy. A risk factor raises the likelihood", ex["sentence"])

    def test_missing_fields(self):
        ex = explain({"source": "clinvar", "detail": {}})
        self.assertEqual(ex["sentence"], "ClinVar's classification for this variant: unknown.")
        self.assertEqual(ex["certainty"]["label"], "unknown")
        self.assertIn("?/4", ex["certainty"]["help"])


class PgxTest(unittest.TestCase):
    def test_sentence_names_what_the_annotation_is_about(self):
        ex = explain(pgx())
        self.assertEqual(
            ex["sentence"],
            "In studies your genotype CT at rs1 has been linked to the efficacy and dosage of the drug "
            "exampledrug. The finding is about patients who have: Hypertension. It does not say whether you "
            "have the condition. A fuller description is below.",
        )
        self.assertEqual(ex["certainty"]["label"], "strong evidence")

    def test_level_four_says_the_evidence_does_not_support_it(self):
        ex = explain(pgx(level="4", category="Toxicity", phenotypes=""))
        self.assertIn("the side effects of the drug exampledrug has been studied, but the evidence does not "
                      "support it.", ex["sentence"])
        self.assertEqual(ex["certainty"]["label"], "no supporting evidence")
        self.assertTrue(ex["certainty"]["help"].endswith("The studies do not support the association."))

    def test_unknown_level_and_category(self):
        ex = explain(pgx(level="", category=""))
        self.assertIn("linked to the response of the drug", ex["sentence"])
        self.assertEqual(ex["certainty"]["label"], "evidence level unknown")


class CpicTest(unittest.TestCase):
    def test_sentence(self):
        ex = explain(cpic())
        self.assertEqual(
            ex["sentence"],
            "Your gene result: GENEA: Poor Metabolizer. The result differs from the usual one. CPIC's "
            "recommendation for the drug exampledrug with this result is below. It is written for the "
            "treating doctor.",
        )
        self.assertEqual(ex["certainty"]["label"], "strong recommendation")

    def test_usual_and_uninterpreted_results(self):
        self.assertIn("The result is the usual one.", explain(cpic(actionable=False))["sentence"])
        self.assertIn("CPIC gives no interpretation for this result.", explain(cpic(actionable=None))["sentence"])

    def test_missing_phenotype_and_unknown_strength(self):
        ex = explain(cpic(phenotype={"GENEA": None, "GENEB": "Normal Metabolizer"}, classification="Tentative"))
        self.assertIn("GENEA: unknown; GENEB: Normal Metabolizer", ex["sentence"])
        self.assertEqual(ex["certainty"]["label"], "Tentative")


class DispatchTest(unittest.TestCase):
    def test_the_language_picks_the_module(self):
        self.assertIn("You have one copy", explain_any(gwas(), {}, "en")["sentence"])
        self.assertIn("Sinulla on yksi kopio", explain_any(gwas(), {}, "fi")["sentence"])
        self.assertIn("Sinulla on yksi kopio", explain_any(gwas(), {})["sentence"])

    def test_unknown_source(self):
        self.assertEqual(explain({"source": "x"})["sentence"], "")

    def test_no_finnish_leaks_into_english(self):
        hits = [gwas(), gwas(effect="", ci=""), gwas(effect="0.3", ci="[0.2-0.4] SD increase"),
                gwas(effect="5.2", ci="z score increase"), clinvar(), clinvar(category="lääkevaste"),
                clinvar(category="riskitekijä"), pgx(), pgx(level="4"), cpic(), cpic(actionable=None)]
        for hit in hits:
            ex = explain(hit)
            texts = [ex["sentence"]] + [part[key] for part in (ex["certainty"], ex["effect"]) if part
                                        for key in ("label", "help")]
            for text in texts:
                self.assertNotRegex(text, r"[äöÄÖ]", text)


if __name__ == "__main__":
    unittest.main()
