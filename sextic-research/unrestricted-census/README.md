# Exact search for five positive sixth powers

`search.cpp` tests all positive integer representations of each specified \(f^6\) as a sum of five sixth powers, allowing repeated bases. It prints one line per right-hand side and stops if it finds a witness. It accepts inclusive bounds between 1 and 1,000,000. The maximum input keeps sixth powers and all intermediate sums within `unsigned __int128`.

```sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra search.cpp -o search
./search --self-test
./search 399001 399300
```

## Complete census through one million

Testing every integer from 1 through 1,000,000 produced exactly 1,000,000 negative decisions. Every summand may be repeated. No relation among the bases is imposed other than the five-to-one equation and positivity. The [row-by-row audit](census-audit.json) has SHA-256 `c3d31858305d410d244864ef1d1ade1cfa2c117a1457395f85828e593f7c0195` over the decision rows. It excludes timestamps and is independent of how the interval is split. In the case of three distinct exceptional summands, the search accounted for 1,033,421,848,420 assignments before subsequent residue filtering.

[census.cpp](census.cpp) is the exact source used in these runs. [search.cpp](search.cpp) extends its optional self-test. Both versions have byte-identical search routines and ordinary entry points. [Source fingerprints and binary comparison](source-audit.json)

To reproduce the full decision digest in a single run, execute these commands in this directory.

```sh
g++ -std=c++20 -O3 -march=native census.cpp -o census
./census --self-test
mkdir -p logs
./census 1 1000000 > logs/run-1-1000000.txt
python3 audit.py logs > reproduced.json
python3 -c 'import json; a,b=[json.load(open(p)) for p in ("reproduced.json","census-audit.json")]; assert all(a[k]==b[k] for k in ("status","rows_checked","coverage_complete","witnesses","rows_sha256","partition_totals"))'
```

The public search history lists Anders Høyer Berg’s exhaustive seven-summand run for right-hand base below 800,000 with zero inputs allowed and right-hand base coprime to seven. Adding two zero inputs covers five positive summands; the factor-of-seven reduction is justified below. The present computation independently rechecks the overlapping interval. [Search history](https://powersums.jorisperrenet.com/)

## Algorithm

After removing all common factors of 2, 3 and 7 forced by the equation, each of those three primes is absent from exactly one summand. All five possible assignments of exceptions are tested. The exceptional bases are generated from sixth-power congruences by the Chinese remainder theorem. The other bases are multiples of 42, reducing their contribution to an ordinary sum of two, three or four sixth powers after division by \(42^6\).

Nine residue bitsets screen possible subtractions. A blocked Bloom filter checks normalized pair sums. Every fingerprint match triggers exact 128-bit recovery, and every witness is tested against the original reduced equation. [Independent exactness argument](exactness.md)

## Verification and performance

The two builds used identical compiler flags and ran one process at a time. Right-hand-side lines matched byte-for-byte, including the assignment count in each of the five partitions. Elapsed times include initialization.

|Inclusive interval|New seconds|Baseline seconds|New peak RSS (KiB)|Baseline peak RSS (KiB)|
|---|---:|---:|---:|---:|
|399001–399300|1.700|6.925|78,208|714,880|
|397001–400000|3.464|32.100|78,080|717,440|

The checks include exhaustive small two-, three- and four-term remainders and their adjacent values, positive cases at the 64- and 128-index bitset boundaries, ten planted positive examples across all five partitions, all seven CRT masks compared with direct substitution for three right-hand sides, and a separate exhaustive five-base search for \(1\le f\le45\). The larger benchmark covered 768,946,764 three-exception assignments. [Self-test output](self-test.txt) · [300-RHS comparison](benchmark-399001-399300.json) · [3,000-RHS comparison](benchmark-397001-400000.json)

A separate replay of all 25,000 right-hand sides from 375001 through 400000 matched every output row of the baseline, including 5,947,141,179 three-exception assignments. The new process took 12.8987 seconds. [Full comparison digest](comparison-375001-400000.json)

To repeat the benchmarks, compile the included `baseline.cpp` with the same flags to `baseline`, then run `python3 bench.py 399001 399300` or `python3 bench.py 397001 400000`.
