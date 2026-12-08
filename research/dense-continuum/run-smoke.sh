#!/bin/sh
set -eu
out=local-results/word-refinement
if [ "$#" -gt 0 ]; then out="$1"; fi
mkdir -p "$out"
python infinite_cube.py word-study --group SU2 --shape 8 4 4 4 --spacing .25 --tau .5 --prefilter .25 --count 5 --chains 8 --sweeps 12 --burn 6 --thin 2 --seed 47 --out "$out/words-coarse.json" >/dev/null
python infinite_cube.py word-study --group SU2 --shape 16 8 8 8 --spacing .125 --tau .5 --prefilter .25 --count 5 --chains 8 --sweeps 12 --burn 6 --thin 2 --seed 48 --out "$out/words-fine.json" >/dev/null
for f in coarse fine; do
  python infinite_cube.py gram-audit "$out/words-$f.json" --q 3/4 > "$out/words-$f.audit.json"
done
python infinite_cube.py gram-audit --control near-null > "$out/near-null.json"
