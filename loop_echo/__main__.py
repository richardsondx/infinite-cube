"""Run with python3 -m loop_echo input.json."""
import argparse
import json
from pathlib import Path
from . import trace

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("input", type=Path)
args = parser.parse_args()
data = json.loads(args.input.read_text(encoding="utf8"))
print(json.dumps(trace(data["rows"], data["order"]), default=str, indent=2))
