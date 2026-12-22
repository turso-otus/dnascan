from __future__ import annotations

import unittest

from dnascan.explain import explain, parse_effect
from dnascan.terms_fi import load_glossary

G = load_glossary([
    "attention deficit-hyperactivity disorder\tADHD\ttrait",
    "body mass index\tpainoindeksi (BMI)\ttrait",
    "Hypertension\tkohonnut verenpaine\ttrait",
    "Age related macular degeneration 4\tsilmänpohjan ikärappeuma 4\ttrait",
    "chronic hepatitis C virus infection\tkrooninen C-hepatiitti\ttrait",
    "glaucoma\tglaukooma (silmänpainetauti)\ttrait",
    "breast carcinoma\trintasyöpä (karsinooma)\ttrait",
    "body height\tpituus\ttrait",
])


def gwas(effect="1.12", ci="[1.05-1.19]", copies=1, evidence=1, category="attention deficit-hyperactivity disorder",
         allele="T", p="p = 2E-9", title=None):
    return {
        "source": "gwas", "title": category if title is None else title, "category": category,
        "rsid": "rs1", "gene": "GENE", "genotype": "CT", "copies": copies, "evidence": evidence,
        "evidence_label": p, "summary": "",
        "detail": {"effect": effect, "ci": ci, "risk_allele": allele},
    }


class ParseEffectTest(unittest.TestCase):
    def test_range_without_direction_is_an_odds_ratio(self):
        e = parse_effect("1.12", "[1.05-1.19]")
        self.assertEqual((e.kind, e.value, e.direction), ("or", 1.12, "up"))
        e = parse_effect("0.946", "[0.93-0.97]")
        self.assertEqual((e.kind, e.direction), ("or", "down"))

    def test_increase_or_decrease_in_the_interval_text_makes_it_a_beta(self):
        e = parse_effect("0.094", "[0.061-0.127] unit decrease")
        self.assertEqual((e.kind, e.value, e.direction, e.unit), ("beta", 0.094, "down", "unit"))
        e = parse_effect("0.023", "[0.015-0.031] kg/m2 increase")
        self.assertEqual((e.kind, e.direction, e.unit), ("beta", "up", "kg/m2"))
        e = parse_effect("0.03", "[NR] SD units increase")
        self.assertEqual((e.kind, e.direction, e.unit), ("beta", "up", "SD units"))

    def test_value_without_a_numeric_interval_is_not_interpreted(self):
        # most such values above 1 are odds ratios, but the source does not say so
        for raw, ci in (("1.035", "NR"), ("50.0", ""), ("1.15", "[NR]"), ("2.04", "(discovery)")):
            e = parse_effect(raw, ci)
            self.assertEqual((e.kind, e.value, e.direction), (None, float(raw), None), (raw, ci))

    def test_cohort_tag_after_the_interval_is_ignored(self):
        e = parse_effect("1.08", "[1.05-1.12] (Oncoarray)")
        self.assertEqual((e.kind, e.direction), ("or", "up"))

    def test_interval_reaching_zero_or_below_cannot_belong_to_an_odds_ratio(self):
        e = parse_effect("0.181", "[-0.34173-0.70373]")
        self.assertEqual((e.kind, e.value, e.direction), (None, 0.181, None))

    def test_other_text_after_the_interval_means_it_is_not_an_odds_ratio(self):
        e = parse_effect("16.2", "[NR] % variance")
        self.assertEqual((e.kind, e.value, e.direction), (None, 16.2, None))

    def test_z_score_is_a_test_statistic_not_an_effect_size(self):
        e = parse_effect("5.46", "z score increase")
        self.assertEqual((e.kind, e.value, e.direction), ("z", 5.46, "up"))
        self.assertEqual(parse_effect("3.1", "[NR] (zscore) decrease").kind, "z")
        self.assertEqual(parse_effect("3.1", "[NR] Z-score decrease").direction, "down")

    def test_negative_value_with_a_direction_word_is_not_interpreted(self):
        e = parse_effect("-0.05", "[0.01-0.09] unit increase")
        self.assertEqual((e.kind, e.direction), (None, None))

    def test_unit_is_cleaned_of_placeholders_and_stray_ranges(self):
        self.assertEqual(parse_effect("0.082", "[NR] NR increase").unit, "")
        self.assertEqual(parse_effect("0.1", "0.08-0.16 unit increase").unit, "unit")
        self.assertEqual(parse_effect("12", "[NR] NR mm3 decrease").unit, "mm3")

    def test_value_below_one_without_an_interval_is_not_interpreted(self):
        # could be a protective odds ratio or a beta whose unit was not recorded
        e = parse_effect("0.62", "[NR]")
        self.assertEqual((e.kind, e.value, e.direction), (None, 0.62, None))

    def test_missing_or_unreadable_value(self):
        for raw in ("", "NR", "abc"):
            e = parse_effect(raw, "[1.0-1.2]")
            self.assertEqual((e.kind, e.value, e.direction), (None, None, None))
        self.assertIsNone(parse_effect("0", "[0-1]").kind)
        self.assertIsNone(parse_effect("-1.2", "[1-2]").kind)

    def test_odds_ratio_of_exactly_one_has_no_direction(self):
        e = parse_effect("1", "[0.9-1.1]")
        self.assertEqual((e.kind, e.direction), ("or", None))


class GwasExplainTest(unittest.TestCase):
    def test_title_is_the_finnish_trait_name(self):
        self.assertEqual(explain(gwas(), G)["title_fi"], "ADHD")
        self.assertIsNone(explain(gwas(category="keratoconus"), G)["title_fi"])

    def test_sentence_says_how_many_copies_of_which_allele(self):
        self.assertIn("yksi kopio alleelista T", explain(gwas(copies=1), G)["sentence"])
        self.assertIn("kaksi kopiota alleelista T", explain(gwas(copies=2), G)["sentence"])

    def test_odds_ratio_above_one_is_described_as_more_likely(self):
        s = explain(gwas("1.12", "[1.05-1.19]"), G)["sentence"]
        self.assertIn("«ADHD»", s)
        self.assertIn("suurempaan todennäköisyyteen", s)
        self.assertIn("vetosuhde 1,12", s)
        self.assertIn("12 % suurempi", s)

    def test_odds_ratio_below_one_is_described_as_less_likely(self):
        s = explain(gwas("0.946", "[0.93-0.97]"), G)["sentence"]
        self.assertIn("pienempään todennäköisyyteen", s)
        self.assertIn("5 % pienempi", s)
        self.assertNotIn("suurempi", s)
        self.assertNotIn("riski", s.lower())

    def test_large_odds_ratio_is_given_as_a_multiple(self):
        s = explain(gwas("3.2", "[2.5-4.1]"), G)["sentence"]
        self.assertIn("3,2-kertainen", s)

    def test_beta_gives_direction_and_unit_but_no_probability(self):
        s = explain(gwas("0.023", "[0.015-0.031] kg/m2 increase", category="body mass index"), G)["sentence"]
        self.assertIn("suurempaan arvoon", s)
        self.assertIn("«painoindeksi (BMI)»", s)
        self.assertIn("0,023 kg/m2", s)
        self.assertNotIn("todennäköisy", s)
        s = explain(gwas("0.094", "[0.061-0.127] unit decrease"), G)["sentence"]
        self.assertIn("pienempään arvoon", s)

    def test_beta_without_a_unit_may_be_a_value_or_a_probability(self):
        # for a disease the catalog's "unit decrease" is usually a change in log-odds
        s = explain(gwas("0.989", "[0.95-1.03] unit decrease"), G)["sentence"]
        self.assertIn("pienempään arvoon tai todennäköisyyteen", s)
        self.assertIn("lähde ei kerro yksikköä", s)
        s = explain(gwas("0.3", "[0.2-0.4] SD units increase"), G)["sentence"]
        self.assertNotIn("todennäköisy", s)

    def test_no_direction_is_claimed_when_the_source_gives_none(self):
        for effect, ci in (("", ""), ("NR", "NR"), ("0.62", "[NR]"), ("1.035", "NR"), ("50.0", ""),
                           ("16.2", "[NR] % variance"), ("0.181", "[-0.34-0.70]")):
            s = explain(gwas(effect, ci), G)["sentence"]
            self.assertNotIn("suurempa", s)
            self.assertNotIn("pienempä", s)
            self.assertIn("ei kerro", s)

    def test_value_above_one_without_interval_is_called_a_probable_odds_ratio_without_grading(self):
        e = explain(gwas("50.0", ""), G)
        self.assertIn("todennäköisesti vetosuhde", e["sentence"])
        self.assertNotIn("kertainen", e["sentence"])
        self.assertEqual((e["effect"]["level"], e["effect"]["label"], e["effect"]["direction"]), (None, "ei tiedossa", None))

    def test_z_score_gives_direction_but_no_size(self):
        e = explain(gwas("5.46", "z score increase", category="body mass index"), G)
        self.assertIn("z-arvon 5,46", e["sentence"])
        self.assertIn("ei vaikutuksen suuruutta", e["sentence"])
        self.assertNotIn("keskihajon", e["sentence"])
        self.assertEqual((e["effect"]["level"], e["effect"]["label"], e["effect"]["direction"]), (None, "ei tiedossa", "up"))

    def test_percent_of_a_standard_deviation_is_not_graded_as_whole_deviations(self):
        e = explain(gwas("6.45", "[5-8] % SD increase"), G)
        self.assertIsNone(e["effect"]["level"])
        self.assertNotIn("6,45 keskihajontaa", e["sentence"])
        self.assertIn("6,45 % SD", e["sentence"])

    def test_odds_ratio_very_close_to_one_does_not_round_to_zero_percent(self):
        s = explain(gwas("1.004", "[1.001-1.007]"), G)["sentence"]
        self.assertIn("alle 1 % suurempi", s)
        self.assertNotIn(" 0 %", s)
        s = explain(gwas("1.00", "[0.99-1.01]"), G)["sentence"]
        self.assertIn("noin 1", s)
        self.assertNotIn("eroa ei ole", s)

    def test_large_odds_ratio_is_an_upper_bound_on_the_change_in_probability(self):
        self.assertIn("enintään noin 1,8-kertainen", explain(gwas("1.8", "[1.5-2.1]"), G)["sentence"])
        self.assertIn("enintään noin 60 % pienempi", explain(gwas("0.4", "[0.3-0.5]"), G)["sentence"])
        self.assertIn("karkeasti 20 % suurempi", explain(gwas("1.2", "[1.1-1.3]"), G)["sentence"])

    def test_numbers_are_written_without_an_exponent(self):
        s = explain(gwas("10500000", "[1-2] unit increase"), G)["sentence"]
        self.assertIn("10500000", s)
        self.assertNotIn("e+", s)
        self.assertIn("0,000012", explain(gwas("0.000012", "[1-2] unit increase"), G)["sentence"])

    def test_placeholder_unit_is_not_printed(self):
        s = explain(gwas("0.082", "[NR] NR increase"), G)["sentence"]
        self.assertNotIn(" NR", s)
        self.assertIn("lähde ei kerro yksikköä", s)

    def test_sentence_names_what_the_study_measured_when_it_differs_from_the_topic(self):
        # the odds ratio is for responding to treatment, not for having the disease
        e = explain(gwas("27.1", "[14.6-50.3]", category="chronic hepatitis C virus infection",
                         title="Response to hepatitis C treatment"), G)
        self.assertIn("«Response to hepatitis C treatment»", e["sentence"])
        self.assertIn("aihepiiri: krooninen C-hepatiitti", e["sentence"])
        self.assertNotIn("ominaisuudelle «krooninen", e["sentence"])
        self.assertEqual(e["title_fi"], "krooninen C-hepatiitti")

    def test_reported_name_that_adds_nothing_to_the_topic_is_given_in_finnish_only(self):
        for title in ("Attention deficit hyperactivity disorder", "ADHD", "Hyperactivity disorder"):
            s = explain(gwas(title=title), G)["sentence"]
            self.assertIn("ominaisuudelle «ADHD»", s, title)
            self.assertNotIn("aihepiiri", s)
        s = explain(gwas(title="Attention deficit hyperactivity disorder (age of onset)"), G)["sentence"]
        self.assertIn("«Attention deficit hyperactivity disorder (age of onset)» (aihepiiri: ADHD)", s)

    def test_bookkeeping_words_in_the_reported_name_do_not_make_it_a_different_trait(self):
        cases = [("Glaucoma (PheCode 365)", "glaucoma", "glaukooma (silmänpainetauti)"),
                 ("Breast cancer", "breast carcinoma", "rintasyöpä (karsinooma)"),
                 ("Height (UKB data field 50)", "body height", "pituus"),
                 ("Standing height (inv-normal transformed)", "body height", None),
                 ("Self-reported glaucoma levels", "glaucoma", "glaukooma (silmänpainetauti)")]
        for title, category, finnish in cases:
            s = explain(gwas(title=title, category=category), G)["sentence"]
            if finnish is None:
                self.assertIn("«%s» (aihepiiri: pituus)" % title, s)
            else:
                self.assertIn("ominaisuudelle «%s»:" % finnish, s, title)

    def test_real_qualifiers_in_the_reported_name_are_kept(self):
        for title in ("Glaucoma in non-smokers", "Glaucoma (age of onset)", "Glaucoma x sex interaction",
                      "Response to glaucoma treatment", "Glaucoma or breast cancer"):
            s = explain(gwas(title=title, category="glaucoma"), G)["sentence"]
            self.assertIn("«%s» (aihepiiri: glaukooma (silmänpainetauti))" % title, s)

    def test_untranslated_trait_is_named_in_english(self):
        s = explain(gwas(category="keratoconus"), G)["sentence"]
        self.assertIn("«keratoconus»", s)

    def test_effect_size_of_an_odds_ratio_is_graded_by_distance_from_one(self):
        cases = [("1.05", 1, "hyvin pieni"), ("0.946", 1, "hyvin pieni"), ("1.2", 2, "pieni"),
                 ("0.7", 2, "pieni"), ("2.0", 3, "kohtalainen"), ("0.4", 3, "kohtalainen"),
                 ("3.5", 4, "suuri"), ("0.2", 4, "suuri")]
        for value, level, label in cases:
            effect = explain(gwas(value, "[0.1-9.9]"), G)["effect"]
            self.assertEqual((effect["level"], effect["label"]), (level, label), value)

    def test_beta_is_graded_only_in_standard_deviations(self):
        effect = explain(gwas("0.3", "[0.2-0.4] SD units increase"), G)["effect"]
        self.assertEqual((effect["level"], effect["label"], effect["direction"]), (3, "kohtalainen", "up"))
        effect = explain(gwas("0.01", "[NR] s.d. decrease"), G)["effect"]
        self.assertEqual((effect["level"], effect["direction"]), (1, "down"))
        effect = explain(gwas("1.23", "[1.21-1.25] unit decrease"), G)["effect"]
        self.assertIsNone(effect["level"])
        self.assertEqual(effect["label"], "ei luokiteltavissa")
        self.assertEqual(effect["direction"], "down")

    def test_unknown_effect_is_said_to_be_unknown(self):
        effect = explain(gwas("", ""), G)["effect"]
        self.assertEqual((effect["level"], effect["label"], effect["direction"]), (None, "ei tiedossa", None))

    def test_certainty_is_worded_from_the_p_value_band_and_kept_apart_from_effect(self):
        self.assertEqual(explain(gwas(evidence=1), G)["certainty"]["label"], "merkitsevä")
        self.assertEqual(explain(gwas(evidence=3), G)["certainty"]["label"], "hyvin vahva")
        self.assertIn("p = 2E-9", explain(gwas(), G)["certainty"]["help"])


class OtherSourcesTest(unittest.TestCase):
    def clinvar(self, category="patogeeninen", significance="Pathogenic", copies=1,
                phenotypes="Age related macular degeneration 4; Basal laminar drusen",
                review="no assertion criteria provided", evidence=0):
        return {
            "source": "clinvar", "title": phenotypes, "category": category, "rsid": "rs2", "gene": "CFH",
            "genotype": "CT", "copies": copies, "evidence": evidence, "evidence_label": "%d/4 tähteä" % evidence,
            "summary": "",
            "detail": {"tracked": {"significance": significance, "review_status": review, "phenotypes": phenotypes}},
        }

    def test_pathogenic_single_copy_mentions_carrier_status(self):
        e = explain(self.clinvar(), G)
        self.assertIn("tautia aiheuttava", e["sentence"])
        self.assertIn("silmänpohjan ikärappeuma 4; Basal laminar drusen", e["sentence"])
        self.assertIn("yksi kopio", e["sentence"])
        self.assertIn("kantajuutta", e["sentence"])
        self.assertIsNone(e["effect"])
        self.assertEqual(e["title_fi"], "silmänpohjan ikärappeuma 4; Basal laminar drusen")

    def test_pathogenic_two_copies_does_not_talk_about_carriers(self):
        s = explain(self.clinvar(copies=2), G)["sentence"]
        self.assertIn("kaksi kopiota", s)
        self.assertNotIn("kantajuutta", s)

    def test_risk_factor_and_drug_response_are_explained_as_what_they_are(self):
        s = explain(self.clinvar("riskitekijä", "risk factor"), G)["sentence"]
        self.assertIn("riskitekijä", s)
        self.assertIn("ei yksin aiheuta", s)
        s = explain(self.clinvar("lääkevaste", "drug response", phenotypes="Clopidogrel response"), G)["sentence"]
        self.assertIn("lääkevaste", s)
        self.assertIn("ei ole sairaus", s)

    def test_untranslated_condition_is_not_repeated_under_its_own_title(self):
        # the card's title already shows the English name
        s = explain(self.clinvar(phenotypes="Basal laminar drusen"), G)["sentence"]
        self.assertNotIn("Basal laminar drusen", s)
        self.assertIn("tautia aiheuttava", s)

    def test_clinvar_without_translated_condition_has_no_finnish_title(self):
        self.assertIsNone(explain(self.clinvar(phenotypes="Basal laminar drusen"), G)["title_fi"])

    def test_clinvar_certainty_is_the_review_status_in_finnish(self):
        c = explain(self.clinvar(review="reviewed by expert panel", evidence=3), G)["certainty"]
        self.assertEqual(c["label"], "asiantuntijapaneelin tarkistama")
        self.assertIn("3/4", c["help"])

    def pgx(self, category="Efficacy", level="3", phenotypes="Hypertension", evidence=2):
        return {
            "source": "pgx", "title": "benazepril", "category": category, "rsid": "rs7079", "gene": "AGT",
            "genotype": "GT", "copies": None, "evidence": evidence, "evidence_label": "Taso " + level,
            "summary": "Patients with the GT genotype and hypertension may have ...",
            "detail": {"phenotypes": phenotypes, "tracked": {"level": level}},
        }

    def test_pgx_sentence_frames_the_english_text(self):
        e = explain(self.pgx(), G)
        self.assertIn("Genotyyppisi GT kohdassa rs7079", e["sentence"])
        self.assertIn("lääkkeen benazepril tehoon", e["sentence"])
        self.assertIn("joilla on: kohonnut verenpaine", e["sentence"])
        self.assertIn("ei kerro, onko sinulla", e["sentence"])
        self.assertIsNone(e["effect"])
        self.assertIsNone(e["title_fi"])

    def test_pgx_with_several_categories_and_no_condition(self):
        s = explain(self.pgx(category="Efficacy;Toxicity", phenotypes=""), G)["sentence"]
        self.assertIn("tehoon ja haittavaikutuksiin", s)
        self.assertNotIn("joilla on", s)

    def test_pgx_without_supporting_evidence_does_not_say_the_genotype_is_linked(self):
        s = explain(self.pgx(level="4", evidence=1), G)["sentence"]
        self.assertNotIn("on tutkimuksissa liitetty", s)
        self.assertIn("näyttö ei tue yhteyttä", s)
        self.assertIn("lääkkeen benazepril tehoon", s)

    def test_pgx_certainty_follows_the_evidence_level(self):
        self.assertEqual(explain(self.pgx(level="1A", evidence=4), G)["certainty"]["label"], "vahva näyttö")
        self.assertEqual(explain(self.pgx(level="2B", evidence=3), G)["certainty"]["label"], "kohtalainen näyttö")
        self.assertEqual(explain(self.pgx(level="3"), G)["certainty"]["label"], "heikko näyttö")
        self.assertEqual(explain(self.pgx(level="4", evidence=1), G)["certainty"]["label"], "ei tukevaa näyttöä")

    def cpic(self, actionable=True, phenotype=None, classification="Strong"):
        return {
            "source": "cpic", "title": "clopidogrel", "category": "CYP2C19", "rsid": "", "gene": "CYP2C19",
            "genotype": "CYP2C19 *17/*38", "copies": None, "evidence": 4, "evidence_label": "CPIC: " + classification,
            "summary": "If considering clopidogrel, use at standard dose (75 mg/day)",
            "detail": {"actionable": actionable, "tracked": {
                "classification": classification,
                "phenotype": phenotype if phenotype is not None else {"CYP2C19": "Rapid Metabolizer"},
            }},
        }

    def test_cpic_sentence_names_the_gene_result_in_finnish(self):
        e = explain(self.cpic(), G)
        self.assertIn("CYP2C19: nopea metaboloija", e["sentence"])
        self.assertIn("poikkeaa tavanomaisesta", e["sentence"])
        self.assertIn("lääkkeelle clopidogrel", e["sentence"])
        self.assertEqual(e["certainty"]["label"], "vahva suositus")
        self.assertIsNone(e["effect"])

    def test_cpic_normal_and_indeterminate_results_are_worded_differently(self):
        self.assertIn("Tulos on tavanomainen", explain(self.cpic(actionable=False), G)["sentence"])
        s = explain(self.cpic(actionable=None, phenotype={"UGT1A1": "Indeterminate", "HLA-B": None}), G)["sentence"]
        self.assertIn("ei anna tälle tulokselle tulkintaa", s)
        self.assertIn("UGT1A1: ei määritettävissä", s)
        self.assertIn("HLA-B: ei tiedossa", s)

    def test_unknown_source_and_missing_detail_do_not_crash(self):
        e = explain({"source": "other", "title": "x"}, G)
        self.assertEqual(e["sentence"], "")
        e = explain({"source": "gwas", "title": "x", "category": "", "detail": None}, G)
        self.assertIn("ei kerro", e["sentence"])


if __name__ == "__main__":
    unittest.main()
