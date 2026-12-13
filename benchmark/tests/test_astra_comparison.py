"""Guard the identity, coverage and method alignment of the two sealed Astra runs."""

import csv
import hashlib
import io
import json
import unittest
from pathlib import Path
from zipfile import ZipFile


REPORTS = Path(__file__).resolve().parents[2] / "reports"


class MatchedAstraTests(unittest.TestCase):
    def test_released_panels(self):
        folders = ((REPORTS / "amide-process-stereo/standard", REPORTS / "astra-63/dec07", "gpt-6.2-astra"),
                   (REPORTS / "astra-63", REPORTS / "astra-63", "gpt-6.3-astra"))
        seen, rosters = set(), {}
        for source, output, model in folders:
            archive = source / "responses.zip"
            with ZipFile(archive) as z, ZipFile(output / "predictions.zip") as sealed:
                audit = json.loads(sealed.read("audit.json"))
                self.assertEqual((audit["model"], audit["reasoning"], audit["tools"]), (model, "medium", []))
                self.assertEqual(audit["response_archive_sha256"], hashlib.sha256(archive.read_bytes()).hexdigest())
                records, batches = (json.loads(z.read(name)) for name in ("responses.json", "membership.json"))
                self.assertEqual(len(records), 71)
                self.assertEqual(set(records), set(batches.values()))
                self.assertEqual(set(batches), rosters.setdefault("batches", set(batches)))
                for record in records.values():
                    self.assertEqual(model, record["model"])
                    self.assertNotIn(record["response_id_sha256"], seen)
                    seen.add(record["response_id_sha256"])
                for split, n in (("validation", 1278), ("test", 3033)):
                    self.assertEqual(sealed.read(f"{split}/frozen.csv"), sealed.read(f"{split}/role.csv"))
                    for mode in ("direct", "retrieval", "calibrated", "site_profile", "role"):
                        raw = sealed.read(f"{split}/{mode}.csv")
                        rows = list(csv.DictReader(io.StringIO(raw.decode())))
                        ids = {r["case_id"] for r in rows}
                        self.assertEqual(len(rows), n)
                        self.assertEqual(len(ids), n)
                        self.assertEqual(ids, rosters.setdefault(split, ids))
                        self.assertTrue(all(0 <= float(r["predicted_yield_pct"]) <= 100 for r in rows))
