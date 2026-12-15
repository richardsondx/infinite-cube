import argparse
import json
from pathlib import Path
from . import width, physical, moments
from .block import run


def render():
    rows = []
    for box in (4, 8, 16, 32, 64):
        for mass in (0, 1):
            lo, hi = physical(box, 4, mass)
            label = "CUTOFF VIOLATED IF INPUT VALID" if lo > 1/2 else "UNRESOLVED"
            rows.append([box, mass, float(lo), float(hi), label])
    data = dict(block=run(), edge=rows, large_beta_witness=[
        [n, width(n, 1), width(n, n)] for n in (2**i for i in range(10))])
    template = Path(__file__).with_name("template.html").read_text(encoding="utf8")
    return template.replace("DATA_HERE", json.dumps(data))


def main():
    p = argparse.ArgumentParser(description="Compare finite mode returns")
    p.add_argument("action", choices=("block", "width", "physical", "moments", "build"))
    p.add_argument("--beta", type=int, choices=(1, 2), default=1)
    p.add_argument("--size", type=int, default=16)
    p.add_argument("--steps", type=int, default=4)
    p.add_argument("--mass", type=int, choices=(0, 1), default=0)
    args = p.parse_args()
    if args.action == "build":
        Path(__file__).with_name("index.html").write_text(render(), encoding="utf8")
        return
    if args.action == "block":
        out = run(beta=args.beta)
    elif args.action == "width":
        out = dict(square=width(args.size, args.size), strip=width(args.size, 1))
    elif args.action == "physical":
        out = dict(interval=physical(args.size, args.steps, args.mass))
    else:
        out = moments(args.size, args.steps, args.mass)
    print(json.dumps(out, default=str, indent=2))


if __name__ == "__main__":
    main()
