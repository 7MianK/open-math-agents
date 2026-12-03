# An unconditional upper bound for a specific quadratic L-value

Let S=2451910157011021615957946=2·37·1409·1663681·14134868843801, Δ=4S and χ(n)=(Δ/n), the primitive even quadratic character of conductor Δ. Here is an unconditional bound

    L(1,χ) < 3.694966.

The quadratic class number formula is hR=√Δ L(1,χ)/2, where h is the ordinary class number and R is the fundamental regulator. The bound implies h<48 as soon as R>120537301628. The five positive prime discriminants 8,37,1409,1663681,14134868843801 generate a totally real multiquadratic genus extension of degree 16 over Q(√S), unramified at all finite primes and split at both infinite places. Thus 16 divides the ordinary class number, and h<48 suffices to prove 3∤h. The independent principal-cycle certificate proves R>120600094364. Thus 3 does not divide the class number of this field. [Fundamental regulator certificate](../r9-linked-sums/real-pair/README.md) · [Independent character-sum and genus-field audit](../r9-class-audit/README.md)

## A uniform smoothing error without a log-conductor loss

Write q=Δ and r=exp(−1/X) with X>0. Fourier inversion for the primitive real even character, whose Gauss sum is √q, gives

    A(r) = ∑ χ(n)rⁿ/n = −q^(−1/2) ∑_{a=1}^{q−1}χ(a) log|1−r exp(2πia/q)|.

Taking r to 1 gives L(1,χ) by Dirichlet convergence and Abel's theorem. The constant log r/2 cancels by character orthogonality. The remaining change in each logarithm, before the factor χ(a), is the nonnegative quantity

    (1/2) log(1 + (1−r)²/(r|1−exp(2πia/q)|²)).

Summing its absolute upper bounds even at nonunits gives

    |L(1,χ)−A(r)|
     ≤ q^(−1/2) log((1−r^q)/(q(1−r)) · r^(−(q−1)/2))
     ≤ √q/(2X).

The first bound uses the full products of the q−1 distances at r and at 1. The second uses (1+r+⋯+r^(q−1))/q≤1. No zero-free regions or conjectures enter.

## Filter four inert primes

Take M=3·11·23·41. Each factor p has χ(p)=−1. P=∏(1+1/p)=∑_{d|M}1/d. Apply the last inequality at scale X/d with coefficient 1/d and sum over d|M. For a resulting integer n the signed convolution gives χ(n)∑_{d|(n,M)}μ(d), leaving exactly the terms with gcd(n,M)=1. Hence

    P L(1,χ) ≤ ∑_{(n,M)=1} χ(n)e^(−n/X)/n + 8√q/X.

Use B=200000000 and X=10¹⁴. Through B the error from removing the exponential is at most B/X. The C++ verifier uses complete multiplicativity to evaluate the filtered character as a signed byte on all n≤B and sums sign·floor(2⁶⁰/n) with an exact 128-bit accumulator. There are 27499094 positive and 27490337 negative terms, and the integer sum is 2290100673452203036. Adding the number of positive terms before dividing by 2⁶⁰ is a rigorous upper bound on the sharp sum. [Implementation](head.cpp) · [Output](head.txt)

For n>B only numbers coprime to 2·37·M can have nonzero filtered character. Put ρ=∏(1−1/p) over these six primes. By inclusion–exclusion the counting function differs from ρt by at most 64 at every real t. Partial summation bounds the remaining absolute sum by

    ρ ∫_{B/X}^∞ e^(−u)du/u + 128/B.

For 0<ε=B/X<1 the integral is at most log(1/ε)−3/8+ε. On [ε,1] use 1−u+u²/2; on [1,∞) the integral is bounded by 1/e<3/8. The rational upper log(X/B)<105/8 is verified by 70 positive exponential terms. Combining these estimates with an integer upper bound for √Δ proves the displayed L-value bound. [Fraction-only bounds](bound.py)

~~~sh
c++ -O3 -std=c++17 head.cpp -lgmp -o /tmp/linked-character-sum
/tmp/linked-character-sum 200000000 > head.txt
python3 bound.py
~~~
