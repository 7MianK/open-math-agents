# Exact search through a supported right-hand base of 3,000,000

The production search for `F=2000001..2100000` was stopped at the user's request after 7,114 consecutive completed heights, ending at 2,007,114. All decisions were `NONE`. The next height is 2,007,115. The two journals and their verified partial and complete metadata are under `../r14-unrestricted/logs/`. [paused.json](paused.json) records both digests and row counts. A separate check of 2,999,991–3,000,000 also found no solution. These intervals do not establish a continuous exclusion through three million.

[search.cpp](search.cpp) splits an outer integer into quotient and residue modulo $B=42^6=5,489,031,744$. To form $x^6$, write $x^3=uB+v$. Its quotient is $u^2B+2uv+\lfloor v^2/B\rfloor$ and its residue is $v^2\bmod B$. Comparison is lexicographic, addition carries and subtraction borrows. All three CRT moduli divide $B$. At the last exceptional term the residues agree, so exact division of the remaining difference by $B$ reduces to subtracting the quotients. The powers of bases up to $F/42$ and the entire normalized remainder search fit in unsigned 128-bit integers. At $F=3,000,000$ the physical sixth power has 130 bits and its quotient has 97 bits. Even the quotient of five maximum powers fits in 100 bits.

The Bloom cap defaults to 2 GiB and accepts a power of two from 1 to 2,048 MiB with `--bloom-mib`. Reducing it coalesces hash blocks and can add false positives. The same mapping is used on insertion and lookup, and every candidate undergoes exact verification. Production used 512 MiB. The upper window's observed peak RSS was 657,608 KiB with this setting and 2,230,468 KiB at the default cap.

The GMP control verifies all 3,000,001 outer powers, 100,000 additions and subtractions, the largest five-term sum and five planted 130-bit target sums across all exceptional partitions. [wide-controls-final.txt](wide-controls-final.txt) The 512 MiB upper window matched an independent arbitrary-precision computation of all partition counts and both caps gave identical decisions. [upper-counts.txt](upper-counts.txt) The previous 5,000-row production journal for 1,575,001–1,580,000 matched byte for byte. [old-overlap.json](old-overlap.json)

To build and reproduce the stored checks, run from this directory.

```
g++ -std=c++20 -O3 -march=native search.cpp -o /tmp/r19-wide-final
/tmp/r19-wide-final --self-test
g++ -std=c++20 -O3 -march=native wide_controls.cpp -lgmpxx -lgmp -o /tmp/r19-wide-controls
/tmp/r19-wide-controls
/tmp/r19-wide-final 2999991 3000000 --bloom-mib 512 > upper-window.out
python check_upper_counts.py
```

If a subsequent run is authorized, `python ../r14-unrestricted/run.py "$PWD/production-512.sh" 2000001 2100000` resumes from the retained full lines. No production process from this directory was left running.
