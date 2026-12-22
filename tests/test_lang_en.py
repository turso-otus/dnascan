from __future__ import annotations

import os
import unittest

from dnascan import lang_en, match_cpic
from dnascan.__main__ import MESSAGES, system_lang
from dnascan.hits import SourceFormatError, require_columns
from dnascan.parser import NOT_23ANDME
from dnascan.update import _explain


class TextTest(unittest.TestCase):
    def test_every_gene_note_has_an_english_text(self):
        notes = [value for name, value in vars(match_cpic).items() if name.startswith("NOTE_")]
        self.assertGreater(len(notes), 5)
        for note in notes:
            self.assertIn(note, lang_en.FIXED)
            self.assertNotRegex(lang_en.text(note), r"[äöÄÖ]")

    def test_not_excluded_note(self):
        self.assertEqual(
            lang_en.text(match_cpic._not_excluded_note(["*2"])),
            "Not excluded: *2. Its defining positions could not be checked.",
        )
        many = lang_en.text(match_cpic._not_excluded_note(["*%d" % n for n in range(2, 13)]))
        self.assertTrue(many.startswith("Not excluded: *2, *3,"))
        self.assertTrue(many.endswith("*9 and 3 more. Their defining positions could not be checked."))

    def test_evidence_labels(self):
        self.assertEqual(lang_en.text("3/4 tähteä"), "3/4 stars")
        self.assertEqual(lang_en.text("Taso 1A"), "Level 1A")
        self.assertEqual(lang_en.text("p = 2E-9"), "p = 2E-9")
        self.assertEqual(lang_en.text("CPIC: Strong"), "CPIC: Strong")

    def test_source_errors(self):
        with self.assertRaises(SourceFormatError) as raised:
            require_columns(["a"], ["a", "b", "c"], "ClinVar")
        self.assertEqual(lang_en.text(str(raised.exception)),
                         "ClinVar: the format of the source file has changed (missing: b, c)")
        self.assertEqual(lang_en.text("ClinVar: lähdetiedostossa ei ole yhtään luettavaa riviä"),
                         "ClinVar: the source file has no readable rows")
        self.assertEqual(lang_en.text("ClinPGx: annotaatiotiedostossa ei ole yhtään luettavaa riviä"),
                         "ClinPGx: the source file has no readable rows")
        self.assertEqual(lang_en.text("CPIC: taulu drug on tyhjä"), "CPIC: the table drug is empty")
        self.assertEqual(lang_en.text("CPIC: taulu drug ei ole kelvollista JSONia"),
                         "CPIC: the table drug is not valid JSON")

    def test_update_errors(self):
        self.assertEqual(lang_en.text(_explain(EOFError())), "The downloaded file is corrupt. Try the update again.")
        self.assertEqual(lang_en.text(_explain(OSError("timed out"))), "The download failed: timed out")
        self.assertEqual(lang_en.text(_explain(OSError("lataus jäi kesken (5 / 10 tavua)"))),
                         "The download failed: it was cut short (5 / 10 bytes)")
        self.assertEqual(lang_en.text(_explain(KeyError("x"))), "Unexpected error: KeyError: 'x'")

    def test_upload_error(self):
        self.assertEqual(lang_en.text(NOT_23ANDME), "The file does not look like 23andMe raw data")

    def test_unknown_text_and_other_values_pass_through(self):
        self.assertEqual(lang_en.text("Normal Metabolizer"), "Normal Metabolizer")
        self.assertIsNone(lang_en.text(None))

    def test_gene_call_translates_notes_and_keeps_the_stored_call(self):
        call = {"gene": "GENEA", "status": match_cpic.ST_PRESUMED, "notes": [match_cpic.NOTE_PRESUMED]}
        shown = lang_en.gene_call(call)
        self.assertEqual(shown["status"], match_cpic.ST_PRESUMED)
        self.assertTrue(shown["notes"][0].startswith("No variants were seen"))
        self.assertEqual(call["notes"], [match_cpic.NOTE_PRESUMED])

    def test_pick(self):
        self.assertEqual([lang_en.pick(v) for v in ("en", "fi", "sv", None, "")], ["en", "fi", "fi", "fi", "fi"])


class ServerTextsTest(unittest.TestCase):
    """Every Finnish message the server and the updater can send has an English text."""

    def test_messages_in_the_code_are_known(self):
        import re

        root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dnascan")
        with open(os.path.join(root, "server.py"), encoding="utf-8") as fh:
            server = fh.read()
        messages = re.findall(r'_error\(\d+, "([^"]+)"\)', server) + re.findall(r'self\._t\("([^"]+)"\)', server)
        self.assertGreaterEqual(len(messages), 8)
        for message in messages:
            self.assertNotEqual(lang_en.text(message), message, message)


class LauncherTest(unittest.TestCase):
    def test_system_language(self):
        self.assertEqual(system_lang({"LANG": "fi_FI.UTF-8"}), "fi")
        self.assertEqual(system_lang({"LANG": "en_FI.UTF-8"}), "fi")
        self.assertEqual(system_lang({"LANG": "en_US.UTF-8"}), "en")
        self.assertEqual(system_lang({"LC_ALL": "de_DE.UTF-8", "LANG": "fi_FI.UTF-8"}), "en")
        self.assertEqual(system_lang({}), "en")

    def test_both_languages_have_the_same_messages(self):
        self.assertEqual(set(MESSAGES["fi"]), set(MESSAGES["en"]))


if __name__ == "__main__":
    unittest.main()
