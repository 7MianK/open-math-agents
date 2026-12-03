#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python pairs.py 4000 10000 >/dev/null
python pairs.py 4000 100000 >/dev/null
python audit.py
table=pairs-4000-100000.tsv
for src in match allmasks two_pairs common11; do
    c++ -std=c++17 -O3 "$src.cpp" -o "$work/$src"
done
"$work/match" 1 65000 "$table" > match-low.txt 2> match-low.log
"$work/match" 65001 168000 "$table" > match.txt 2> match.log
"$work/match" 4475 4475 "$table" control > match-control.txt 2> match-control.log
python match_controls.py >/dev/null
"$work/allmasks" 3001 17483 0 "$table" control > unrestricted-control.txt 2> unrestricted-control.log
"$work/allmasks" 1 3000 0 "$table" > unrestricted-low.txt 2> unrestricted-low.log
"$work/allmasks" 3001 168000 0 "$table" > unrestricted.txt 2> unrestricted.log
python two_controls.py
"$work/two_pairs" "$table" run unused > two-pairs.txt 2> two-pairs.log
"$work/two_pairs" "$table" control two-control-input.txt > two-control.txt 2> two-control.log
python common11_controls.py
"$work/common11" 400 > common11.txt 2> common11.log
python verify.py
