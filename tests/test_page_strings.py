"""The page keeps its texts in two tables, one per language. They must not drift apart."""
from __future__ import annotations

import os
import re
import unittest

PAGE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dnascan", "static", "index.html")
_KEY = re.compile(r"^  ([A-Za-z]\w*):", re.MULTILINE)


def tables():
    with open(PAGE, encoding="utf-8") as fh:
        page = fh.read()
    fi = page.split("// --- strings: fi ---")[1].split("// --- strings: en ---")[0]
    en = page.split("// --- strings: en ---")[1].split("// --- strings: end ---")[0]
    rest = page.split("// --- strings: end ---")[1]
    return fi, en, rest


class PageStringsTest(unittest.TestCase):
    def test_both_languages_have_the_same_keys(self):
        fi, en, _ = tables()
        fi_keys, en_keys = _KEY.findall(fi), _KEY.findall(en)
        self.assertGreater(len(fi_keys), 100)
        self.assertEqual(len(fi_keys), len(set(fi_keys)))
        self.assertEqual(fi_keys, en_keys)

    def test_every_text_the_script_uses_exists(self):
        fi, _, rest = tables()
        keys = set(_KEY.findall(fi))
        used = set(re.findall(r"\bL\.([A-Za-z]\w*)", rest))
        self.assertGreater(len(used), 100)
        self.assertEqual(used - keys, set())
        self.assertEqual(keys - used, set())

    def test_lookup_tables_have_the_same_entries(self):
        fi, en, _ = tables()
        for name in ("steps", "statuses", "categories", "tracked", "geneStates"):
            def entries(table):
                block = table.split("  %s: {" % name)[1].split("}")[0]
                return re.findall(r'(?:"([^"]+)"|\b(\w+)):\s*"', block)
            self.assertEqual(entries(fi), entries(en), name)
            self.assertTrue(entries(fi), name)

    def test_english_table_has_no_finnish_text(self):
        _, en, rest = tables()
        # the keys of the lookup tables are stored values and stay as they are
        values = re.sub(r'"[^"]*":', "", en)
        self.assertNotRegex(values, r"[äöÄÖ]")
        # and nothing is written straight into the script any more
        script = re.sub(r"//.*", "", rest)
        script = re.sub(r'"(?:arvioitu|osittainen|oletus|epäselvä|ei tulkittavissa|ei arvioitavissa|'
                        r'patogeeninen|lataus)"', "", script)
        self.assertNotRegex(script, r"[äöÄÖ]")


if __name__ == "__main__":
    unittest.main()
