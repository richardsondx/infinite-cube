"""Keep the public tool routing skill in sync with the CLI and research replays."""
from pathlib import Path
import re
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parent
SKILL = ".agents/skills/yang-mills-toolchain/SKILL.md"
INDEX = ROOT / SKILL.replace("SKILL.md", "references/instrument-index.md")


class ToolchainDocs(unittest.TestCase):
    def test_cli_inventory_matches_help(self):
        help_text = subprocess.check_output(
            [sys.executable, "infinite_cube.py", "--help"], cwd=ROOT, text=True
        )
        choices = set(re.search(r"\{([a-z0-9,-]+)\}", help_text)[1].split(","))
        documented = re.findall(r"^\| `([a-z][a-z0-9-]*)` \|", INDEX.read_text(), re.M)
        self.assertEqual(len(documented), len(set(documented)))
        self.assertEqual(set(documented), choices)

    def test_replay_inventory_matches_checkout(self):
        shipped = {
            path.relative_to(ROOT).as_posix()
            for suffix in ("*.py", "*.sh")
            for path in (ROOT / "research").rglob(suffix)
            if path.is_file() and "__pycache__" not in path.parts
        }
        listed = set(re.findall(r"`(research/[^ `]+\.(?:py|sh))`", INDEX.read_text()))
        self.assertEqual(listed, shipped)

    def test_agent_entry_points_and_local_links(self):
        for entry in ("AGENTS.md", "README.md"):
            self.assertIn(f"]({SKILL})", (ROOT / entry).read_text())
        for doc in (ROOT / SKILL, INDEX):
            for target in re.findall(r"\]\(([^)]+)\)", doc.read_text()):
                if target.startswith(("http:", "https:")):
                    continue
                relative = target.split("#", 1)[0]
                if relative:
                    self.assertTrue((doc.parent / relative).is_file(), (doc, target))
