import json
import subprocess
import sys
import unittest
from pathlib import Path

from periodic_wrap import audit, no_duplicates

ROOT = Path(__file__).parent
EXAMPLE = ROOT / "examples" / "periodic-wrap-inconclusive.json"

def example():
    return json.loads(EXAMPLE.read_text())

class AuditTests(unittest.TestCase):
    def test_real_cli_entry_point_fails_closed_on_oversized_bound(self):
        r = subprocess.run([sys.executable, str(ROOT / "infinite_cube.py"),
                            "periodic-wrap", str(EXAMPLE)], check=True, capture_output=True, text=True)
        out = json.loads(r.stdout)
        self.assertEqual(out["status"], "inconclusive")
        self.assertEqual(out["remaining_closing_steps"], 15)
        self.assertEqual(out["backward_upper"], "16/289")
        self.assertIsNone(out["continuum_verdict"])

    def test_positive_violation_survives_wrap(self):
        p = example(); p["signed_contrast"] = ["1/10","1/8"]
        self.assertEqual(audit(p)["status"], "forward_violation")

    def test_negative_total_already_suffices(self):
        p = example(); p["signed_contrast"] = ["-1/10","-1/100"]
        self.assertEqual(audit(p)["status"], "forward_negative")

    def test_zero_after_subtraction_is_not_strict(self):
        p = example(); p["signed_contrast"] = ["16/289","1/8"]
        self.assertEqual(audit(p)["status"], "inconclusive")

    def test_bad_timing(self):
        p = example(); p["steps"]["circumference"] = 15
        with self.assertRaises(ValueError):
            audit(p)

    def test_floating_normalizer_rejected(self):
        p = example(); p["adjoint_correlation_upper"] = 0.1
        with self.assertRaises(ValueError):
            audit(p)

    def test_duplicate_json_key_rejected(self):
        with self.assertRaises(ValueError):
            json.loads('{"q_squared":1,"q_squared":2}',object_pairs_hook=no_duplicates)

if __name__ == '__main__':
    unittest.main()
