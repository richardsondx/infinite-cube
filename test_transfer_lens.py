import json
from pathlib import Path
import subprocess
import sys
import unittest


class TransferLensTest(unittest.TestCase):
    def test_examples_and_controls(self):
        script = Path(__file__).resolve().parent/'transfer_lens'/'check.py'
        results = json.loads(subprocess.check_output([sys.executable, '-I', str(script)]))
        self.assertEqual(len(results), 7)
        self.assertEqual(results['soft']['result']['rank_above_target_lower'], 1)
