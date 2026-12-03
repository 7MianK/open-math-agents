# Accelerated exact search for one sixth power equal to five

[search.cpp](search.cpp) keeps the original engine's CRT candidates, exceptional assignments, numeric ranges, exact 128-bit arithmetic, Bloom construction and decisions. In a paired benchmark of 600 right-hand bases from 1,580,001 through 1,580,600, the search loop averaged 2.61 CPU seconds against 15.71 for the reference, a factor of 6.02. Construction of the 1 GiB Bloom table averaged about 30 CPU seconds in both engines. The benchmark uses GCC 14.2, `-O3 -march=native`, on an AMD EPYC 9V74. The two runs per binary use the same initialized table. [Reference times](pilot-reference.time) · [Accelerated times](pilot-fast.time)

The source copy [reference.cpp](reference.cpp) is byte-for-byte identical to `../r14-unrestricted/search.cpp`, SHA-256 `3e0dc6d6dc5c802b379e0615dce1c393f2be65ab703bf491bfe2442a0b78c45a`. Profiling that source on the same window attributed 8.60 CPU seconds to 29,202,184 `solvePair` calls and 7.54 seconds directly to the modular scans used by `solveThree`. These were the two largest costs after initialization. [gprof record](profile-reference.txt)

## Correctness of the modular filter

For a modulus $m$, let $R_k(m)$ be the residues expressible as a sum of $k$ sixth powers modulo $m$, including zero summands at the residue level. The program starts with every sixth-power residue, then performs $k-1$ exact finite sumset steps. For an indexed integer value $a_i$, row $r$ sets bit $i$ precisely when $r-a_i\bmod m$ belongs to $R_k(m)$. The construction groups equal $a_i\bmod m$ before copying bitsets. A row with no set bits rejects the whole query, and a modulus with $R_k(m)=\mathbb Z/m\mathbb Z$ imposes no test.

The moduli are $64,81,49,13,19,31,37,43,61,67,73,79,109,139,223$. Reducing modulo 81 and 49 implies the previous tests modulo nine and seven. The six additional primes have incomplete two-summand residue sets. If an indexed value extends to a true solution, that solution supplies the necessary residue representation for every modulus. Hence the stronger intersection retains every genuine representation. For a 128-bit target $T=L+2^{64}H$, the implementation evaluates $(L\bmod m+(H\bmod m)(2^{64}\bmod m))\bmod m$ using small constant divisors.

With AVX-512 the scanner intersects eight 64-bit words per block, clips its low and high lanes to the requested half-open index interval, and visits surviving lanes and bits in ascending order. Padding is zero. The scalar fallback intersects the same rows and uses the same two endpoint masks. This preserves the first genuine solution even if several are possible. Exceptional-assignment counts are calculated in the unchanged outer recursion, before this sieve. The original upper base limit of 2,020,590 and the 128-bit overflow check also remain in force.

## Checks

* The original self-test and large planted controls give byte-identical transcripts, including positive targets in each of the five exceptional partitions, tests across bitset boundaries and exhaustive small examples. [Self-test](self-test.txt) · [Large planted controls](controls.txt)
* A separate deterministic check uses direct 128-bit remainders and independently enumerated sumsets. It compares all indices and the earliest returned index on 4,050 ranges, with 32,061 allowed indices. The test includes true planted values, random 126-bit integers and ranges touching 64-bit and 512-bit block boundaries. Both the native vector implementation and the scalar fallback pass. [Check source](mask_controls.cpp) · [Vector record](mask-controls.txt) · [Scalar record](mask-scalar.txt)
* The 5,000 production rows for bases 1,570,001–1,575,000 match the original journal byte for byte. The five partition totals are 63, 2,129,932, 2,136,050, 2,551,096 and 80,974,351,237. Digest `9de5ab72a7977e3d1861afd71f1a518e18bbcf7e34aaa8aa8e8ec39eca1082d4`. [Journal comparison](overlap-5000.json)

## Reproduction

```
g++ -std=c++20 -O3 -march=native search.cpp -o /tmp/r18-fast
/tmp/r18-fast --self-test
g++ -std=c++20 -O3 -march=native controls.cpp -o /tmp/r18-fast-controls
/tmp/r18-fast-controls
g++ -std=c++20 -O3 -march=native mask_controls.cpp -o /tmp/r18-fast-masks
/tmp/r18-fast-masks
g++ -std=c++20 -O3 -march=native -mno-avx512f mask_controls.cpp -o /tmp/r18-scalar-masks
/tmp/r18-scalar-masks
/tmp/r18-fast 1570001 1575000 > overlap-5000.out
python verify_overlap.py overlap-5000.out ../r14-unrestricted/logs/1570001-1575000.txt
g++ -std=c++20 -O3 -march=native '-DENGINE="reference.cpp"' benchmark.cpp -o /tmp/r18-ref-bench
g++ -std=c++20 -O3 -march=native benchmark.cpp -o /tmp/r18-fast-bench
/tmp/r18-ref-bench 1580001 1580600 2 > reference.rows
/tmp/r18-fast-bench 1580001 1580600 2 > fast.rows
cmp reference.rows fast.rows
```

The original `../r14-unrestricted/run.py` accepts `/tmp/r18-fast` as its executable and writes the usual resumable decision journals. The production output format and maximum bound are identical.

## Faster Bloom initialization

[search-prefetch.cpp](search-prefetch.cpp) adds a 64-entry write queue when initializing the same Bloom table. Each unordered pair enters the queue once, its hash, block and fingerprint are unchanged, and the queue drains at the end of each row. The only write operation is bitwise OR. This gives the same table for every search bound. [bloom_bench.cpp](bloom_bench.cpp) also checked the entire table for 128,008,000 unordered pairs byte for byte against the original construction, with three lookahead settings. [Build comparison](bloom-bench.txt)

At the 1,580,600 benchmark bound the 1 GiB initialization took 14.33 CPU seconds. The source passed the planted-target controls, both 600-base benchmark repeats, and a separate full production journal of 5,000 bases from 1,575,001 through 1,580,000. Its digest is `a8fccbd161a821408596ec7c5b18898f8e1f1a32ce4f9bdd79fa2274c12890b8`. [Benchmark](pilot-prefetch.time) · [Journal comparison](overlap-prefetch-5000.json)

```
g++ -std=c++20 -O3 -march=native search-prefetch.cpp -o /tmp/r18-fast-prefetch
/tmp/r18-fast-prefetch --self-test
/tmp/r18-fast-prefetch 1575001 1580000 > overlap-prefetch-5000.out
python verify_overlap.py overlap-prefetch-5000.out ../r14-unrestricted/logs/1575001-1580000.txt
```
