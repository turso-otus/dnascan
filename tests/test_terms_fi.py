from __future__ import annotations

import unittest

from dnascan import terms_fi
from dnascan.terms_fi import (
    CPIC_PHENOTYPE, REVIEW_STATUS, SIGNIFICANCE,
    category_fi, is_measurement, load_glossary, phrase, search_categories, trait_fi,
)

G = load_glossary([
    "# comment line",
    "",
    "type 2 diabetes mellitus\ttyypin 2 diabetes\ttrait",
    "triglyceride measurement\ttriglyseridit\tlab",
    "body height\tpituus",
    "platelet count\tverihiutaleiden määrä",
    "neuroticism measurement\tneuroottisuus\ttrait",
    "Hypertension\tkohonnut verenpaine\ttrait",
    "attention deficit-hyperactivity disorder\tADHD (aktiivisuuden ja tarkkaavuuden häiriö)\ttrait",
    "body height\ttoinen käännös\ttrait",
])


class GlossaryTest(unittest.TestCase):
    def test_exact_term_is_translated_whatever_its_case(self):
        self.assertEqual(trait_fi("Type 2 Diabetes Mellitus", G), "tyypin 2 diabetes")

    def test_first_translation_of_a_repeated_term_wins(self):
        self.assertEqual(trait_fi("body height", G), "pituus")

    def test_unknown_term_has_no_translation(self):
        self.assertIsNone(trait_fi("keratoconus", G))
        self.assertIsNone(trait_fi("", G))

    def test_unknown_measurement_keeps_its_name_and_says_what_kind_it_is(self):
        self.assertEqual(trait_fi("testican-1 measurement", G), "testican-1 – mittaus")
        self.assertEqual(trait_fi("ephrin type-B receptor 4 amount", G), "ephrin type-B receptor 4 – pitoisuus")
        self.assertEqual(trait_fi("interleukin-6 levels", G), "interleukin-6 – pitoisuus")
        self.assertEqual(trait_fi("CD4-positive T cell count", G), "CD4-positive T cell – määrä")
        self.assertEqual(trait_fi("omega-3 to total fatty acids ratio", G), "omega-3 to total fatty acids – suhde")
        self.assertEqual(trait_fi("cholesterol to total lipids in IDL percentage", G), "cholesterol to total lipids in IDL – osuus")

    def test_amount_of_something_in_a_sample_names_the_sample(self):
        self.assertEqual(
            trait_fi("amount of sodium channel subunit beta-4 in blood serum", G),
            "sodium channel subunit beta-4 – pitoisuus seerumissa",
        )
        self.assertEqual(trait_fi("amount of layilin in blood", G), "layilin – pitoisuus veressä")
        self.assertEqual(trait_fi("amount of diglyceride", G), "diglyceride – pitoisuus")

    def test_lipoprotein_subfraction_is_a_measurement_even_without_the_word(self):
        self.assertEqual(trait_fi("total lipids in large HDL", G), "total lipids in large HDL – mittaus")
        self.assertEqual(trait_fi("total cholesterol in IDL", G), "total cholesterol in IDL – mittaus")
        self.assertTrue(is_measurement("total cholesterol in small VLDL", G))
        self.assertFalse(is_measurement("family history of cancer", G))

    def test_clinical_or_behavioural_term_named_like_a_measurement_is_not_one(self):
        for term in ("asthma exacerbation measurement", "rosacea severity measurement",
                     "Immunosuppressant use measurement", "feeling tense measurement",
                     "sitting height ratio", "pain level", "alcohol consumption measurement",
                     "emphysema pattern measurement", "depressive symptom count"):
            self.assertFalse(is_measurement(term, G), term)
            self.assertIsNone(trait_fi(term, G), term)
        self.assertTrue(is_measurement("testican-1 measurement", G))

    def test_category_with_several_traits_translates_the_ones_it_knows(self):
        self.assertEqual(
            category_fi("attention deficit-hyperactivity disorder, bipolar disorder", G),
            "ADHD (aktiivisuuden ja tarkkaavuuden häiriö), bipolar disorder",
        )

    def test_category_with_nothing_known_has_no_translation(self):
        self.assertIsNone(category_fi("keratoconus, QRS amplitude", G))
        self.assertIsNone(category_fi("", G))

    def test_whole_category_is_tried_before_it_is_split_at_commas(self):
        g = load_glossary(["cancer, breast\trintasyöpä\ttrait"])
        self.assertEqual(category_fi("cancer, breast", g), "rintasyöpä")


class MeasurementTest(unittest.TestCase):
    def test_glossary_decides_for_terms_it_knows(self):
        self.assertTrue(is_measurement("triglyceride measurement", G))
        self.assertFalse(is_measurement("neuroticism measurement", G))
        self.assertFalse(is_measurement("type 2 diabetes mellitus", G))

    def test_glossary_term_without_a_kind_is_judged_by_its_name(self):
        self.assertTrue(is_measurement("platelet count", G))
        self.assertFalse(is_measurement("body height", G))

    def test_unknown_term_is_a_measurement_only_when_named_like_one(self):
        self.assertTrue(is_measurement("testican-1 measurement", G))
        self.assertTrue(is_measurement("amount of layilin in blood", G))
        self.assertFalse(is_measurement("keratoconus", G))
        self.assertFalse(is_measurement("", G))

    def test_a_disease_next_to_a_measurement_is_not_hidden_as_a_measurement(self):
        self.assertFalse(is_measurement("type 2 diabetes mellitus, triglyceride measurement", G))
        self.assertTrue(is_measurement("triglyceride measurement, testican-1 measurement", G))


class SearchTest(unittest.TestCase):
    def test_finnish_word_finds_the_english_terms(self):
        self.assertEqual(search_categories("verenpaine", G), ["hypertension"])
        self.assertEqual(search_categories("ADHD", G), ["attention deficit-hyperactivity disorder"])

    def test_no_match_and_too_short_terms_find_nothing(self):
        self.assertEqual(search_categories("zzz", G), [])
        self.assertEqual(search_categories("a", G), [])

    def test_result_is_limited(self):
        g = load_glossary(["term %d\tsama sana %d\ttrait" % (i, i) for i in range(100)])
        self.assertEqual(len(search_categories("sama", g, limit=7)), 7)


class PhraseTest(unittest.TestCase):
    def test_known_phrase_is_translated_whatever_its_case(self):
        self.assertEqual(phrase(CPIC_PHENOTYPE, "Poor Metabolizer"), "hidas metaboloija")
        self.assertEqual(phrase(SIGNIFICANCE, "Pathogenic"), "tautia aiheuttava")

    def test_unknown_phrase_is_returned_as_it_is(self):
        self.assertEqual(phrase(CPIC_PHENOTYPE, "Something New"), "Something New")

    def test_combined_classification_is_translated_part_by_part(self):
        self.assertEqual(phrase(SIGNIFICANCE, "Pathogenic; risk factor"), "tautia aiheuttava, riskitekijä")
        self.assertEqual(
            phrase(SIGNIFICANCE, "Pathogenic/Likely pathogenic"),
            "tautia aiheuttava, todennäköisesti tautia aiheuttava",
        )

    def test_phrase_containing_a_comma_is_matched_whole_first(self):
        self.assertEqual(
            phrase(REVIEW_STATUS, "criteria provided, multiple submitters, no conflicts"),
            "useita lähettäjiä, ei ristiriitoja",
        )


class ShippedGlossaryTest(unittest.TestCase):
    def test_shipped_file_loads_and_is_well_formed(self):
        glossary = terms_fi.default_glossary()
        self.assertGreater(len(glossary), 500)
        for key, (name, kind) in glossary.items():
            self.assertEqual(key, key.lower())
            self.assertTrue(name.strip(), key)
            self.assertIn(kind, ("lab", "trait"), key)

    def test_shipped_file_knows_common_conditions(self):
        self.assertEqual(trait_fi("type 2 diabetes mellitus"), "tyypin 2 diabetes")
        self.assertFalse(is_measurement("type 2 diabetes mellitus"))


if __name__ == "__main__":
    unittest.main()
