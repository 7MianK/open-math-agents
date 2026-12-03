# Exactly which ratios pass every local test?

Fix coprime positive integers $U>V$ and put $K=U^6-V^6$. A sextic identity with right-hand base and one summand in ratio $U:V$ requires four further rational sixth powers summing to $K$. Multiplying by a common denominator recovers the integer homogeneous equation. The following criterion determines solvability over every completion of the rationals, leaving global rational solvability open.

The same finite-prime criterion applies at the finite places to every nonzero rational coefficient $K$. At the real place positive $K$ is represented by four positive real sixth powers.

## The criterion

For $p\in\{2,3,7,31\}$ put $m_p=\lfloor v_p(K)/6\rfloor$ and $N_p=K/p^{6m_p}$. All four conditions in the table are necessary and together they suffice for local solubility everywhere.

| Prime | Condition |
|---|---|
| 2 | $N_2\bmod8\in\{1,2,3,4\}$ |
| 3 | $N_3\bmod9\in\{1,2,3,4\}$ |
| 7 | $N_7\bmod7\in\{1,2,3,4\}$ |
| 31 | $6\mid v_{31}(K)$ |

For example, $43:21$ passes the first three tests and fails the fourth. The ratio $43:42$ passes all four. Examples isolating each of the four local obstructions appear in [the certificate](finite-certificate.json).

A representation over $\mathbb Q_p$ amounts to a primitive integral solution of $\sum a_i^6=K t^6$ with $t\ne0$ when $K$ is an integer. Multiply $(x_1,x_2,x_3,x_4,1)$ by a common power of $p$ to normalize the smallest of its five valuations to zero. The distinct primes can require different local normalizations.

## Primes 2, 3 and 7

Take $m=\min_i v_p(x_i)$ in a representation. At least one of the four normalized entries $p^{-m}x_i$ is a unit. Let $r$ be the number of those units. Sixth powers of units give residue 1 modulo 8, 9 and 7 respectively; sixth powers of nonunits give zero. The normalized sum is congruent to $r\in\{1,2,3,4\}$. Its valuation is less than six, so $m=\lfloor v_p(K)/6\rfloor$. This proves necessity.

Conversely, if the indicated residue is $r$, then $N_p-(r-1)$ is a sixth power of a unit. Take $r-1$ additional entries equal to 1 and all other entries zero, then undo the scaling. To verify the assertion about sixth powers, at 7 apply Hensel's lemma to $x^6-a$ at 1. At 2, the integral polynomial $((1+4s)^6-1)/8$ reduces to $s$ modulo 2 with unit derivative. At 3, $((1+3s)^6-1)/9$ reduces to $2s$ modulo 3 with unit derivative. These polynomials map onto the respective rings of local integers by Hensel's lemma.

## Prime 31

The nonzero sixth powers modulo 31 are $1,2,4,8,16$. A sum of one to four of these values is a positive integer at most 64. Its binary digit sum is at most four, whereas 31 and 62 each have digit sum five. Thus all such sums are nonzero modulo 31. In any local representation the valuation of the total is exactly six times the smallest valuation of an entry. Conversely, every residue from 1 through 30 has at most four ones in its binary expansion. It is therefore represented by four sixth powers, with at least one nonzero entry. The corresponding partial derivative $6x^5$ is a unit, so Hensel lifts that representation to every unit with the prescribed residue.

## All other primes

For each remaining prime $p\ge5$ there is a nonzero solution to $\sum_{i=1}^4x_i^6=0$ modulo $p$. If $p\equiv1\pmod4$, the cyclicity of $\mathbb F_p^\times$ makes $-1$ a sixth power. For $p\equiv3\pmod4$ with $p>400$, use the smooth projective Fermat curve $A^6+B^6+C^6=0$ of genus 10. The Hasse–Weil bound gives at least $p+1-20\sqrt p>0$ rational points over $\mathbb F_p$. None has $C=0$, since $-1$ is not a square. Consequently $-1$ is a sum of two sixth powers. For the 39 primes $5\le p\le400$ with $p\equiv3\pmod4$, direct enumeration finds $-1$ as a sum of at most three sixth powers in every case except 7 and 31. Explicit witnesses appear in [the finite certificate](finite-certificate.json).

At a nonzero point modulo $p$, at least one derivative $6x_i^5$ is a unit. The same residue tuple thus lifts to a representation of *every* target in $p\mathbb Z_p$. Given arbitrary $K\in\mathbb Q_p$, choose $n$ with $p^{6n}K\in p\mathbb Z_p$, lift, and divide every entry by $p^n$. This works even when a unit target has no integral representation.

If all four local coordinates are required to be nonzero, perturb any initially zero coordinates by sufficiently small nonzero elements. A nonzero coordinate retains its sixth-power unit class after this perturbation of the sum and can be adjusted accordingly. For 2 and 3 the explicit open unit classes above give the same conclusion.

## Reproduction

Run `python3 verify.py` and compare against `finite-certificate.json`. Run `python3 verify.py --ratio 43 21` to test one ratio. The script uses the standard library, enumerates the exceptional finite fields, and checks the criterion against every unordered quadruple of positive integers from 1 through 11.
