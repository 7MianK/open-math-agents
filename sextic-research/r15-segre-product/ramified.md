# Ramified-prime tests for binary sixth powers

Write `r,s` for positive coprime integers, `L=r²+s²` and `D=r⁴−r²s²+s⁴`. Their gcd is one. In a coprime factor allocation `L=A a⁶`, `D=B b⁶`, the Gaussian and Eisenstein descents supply representatives

```
r+is=εα z⁶,         r²+ωs²=β w⁶,        ω²+ω+1=0.
```

The Gaussian unit `ε` can have any of its four values. All six Eisenstein units are already included among the candidates for `β`. The following tests couple the allocation of a prime in one factor to the representative for the other factor.

**Odd `p|A`.** Since `p|r²+s²`, both coordinates are units and `s²≡−r² mod p`. Thus `r²(1−ω)/β` must be a sixth power in the residue algebra. If `p≡5 mod 12`, that algebra is `Fₚ²`, and squares in `Fₚ*` are already sixth powers since `gcd(6,p−1)=2`. Consequently

```
((1−ω)/β)^((p²−1)/6) = 1 in Fₚ².
```

If `p≡1 mod 12`, let `c₁,c₂` be the two components of `(1−ω)/β` in `Fₚ×Fₚ`. Both are units. The ratio `c₁/c₂` must be a sixth power and `c₁` must be a square in `Fₚ*`. These conditions also suffice to select a common unit square multiplier for this residue test. They follow from the cyclic quotient `Fₚ*/(Fₚ*)⁶` of order six.

**Odd `p|B`.** Such a prime is `1 mod 12`. For `z₀=r/s mod p` we have `z₀⁴−z₀²+1=0`. Put `α=a+ib`, choosing either square root of `−1` for `i mod p`. Taking the ratio of the two Gaussian components cancels `s`. For at least one of the four possible `z₀` the scalar

```
(z₀+i)(a−ib) / ((z₀−i)(a+ib))
```

must be a sixth power modulo `p`. A Gaussian unit changes the component ratio by at most a sign. Here `−1` itself is a sixth power. The denominators are units by the quartic equation and coprimality of `A,B`. The program tests all the relevant ramified primes and retains five genuine positive pairs as controls. [Implementation](ramified.py)

## The final candidate for 173:84

The unbounded-second calculation tested all 43,772,258 primitive first shapes of height at most 12,000. Local conditions excluded 43,556,239. The rational-factor, Gaussian and joint tests then excluded 205,351, 9,683 and 984 respectively. Only `(2436,6089)` survived. Its sixth-power-free binary residual has factorization

```
N=17⁵·89·257·22453·51517·2530001⁵·1189825338833041⁵.
```

The sole surviving coprime allocation has `B=22453·51517=1156711201`, `A=N/B`. The two surviving Eisenstein representatives are `36985+7056ω` and `7056+36985ω`. At `p=17`, an inert prime dividing `A`, these reduce to `10+ω` and `1+10ω`. In `F₁₇²` the respective quotients `(1−ω)/β` are `7+ω` and `11+ω`. Raising these to the 48th power yields `ω` and `−1−ω`. Neither equals one, so both representatives fail the necessary condition. This excludes the final candidate at all heights. Thus **for 173:84 both shape heights would have to exceed 12,000**. [Enumeration](free-173-84-12000.txt) · [Intermediate candidate](free-173-84-12000.jsonl) · [Ramified check](ramified-live.txt)

As an independent cross-check, the Mordell curve required by a distinct representation has certified rational rank bounds `[0,2]`; both number fields used by PARI's 2-descent passed `bnfcertify`. An elementary two-isogeny computation bounded the two rational squareclass images by four each, also giving upper bound two. The rank bounds alone leave this candidate open. The exclusion above uses its residue at 17. [GP calculation](live-rank.gp) · [GP output](live-rank.txt) · [Two-isogeny check](rank_upper.py)

```sh
python3 free_second.py 12000 173 84
python3 ramified.py free-173-84-12000.jsonl
python3 rank_upper.py free-173-84-12000.jsonl
gp -q -f live-rank.gp
```
