# A second pair of elliptic projections for fixed-field searches

Use the notation of the [fixed-field construction](../r9-fixed-field/README.md). Let C=32N and q=a⁶+32b⁶. An affine point with Z rational gives a genus-two point V=Z³ on

    C V²=c⁶+15a²c⁴+15a⁴c²+q.

Mapping to x=Cc², y=C²V gives the Weierstrass curve with coefficients [0,15a²C,0,15a⁴C²,qC³]. If c≠0, the reciprocal chart x=qC/c², y=qC²V/c³ gives the model [0,15a⁴C,0,15a²qC²,q²C³].

For the two locally soluble curves with d=2 and a/b=132/103, the direct elliptic curve at zero-based seed 71 and the reciprocal one at seed 193 both have Mordell–Weil rank upper bound zero and trivial torsion. Only the point at infinity survives on the elliptic target. The finite chart produces affine elliptic points. The exceptional c=0 and the points over infinity on the compactified genus-31 source require respectively q/C and 1/C to be rational sixth powers. Each fails at a prime of N where q and 32 are units and the valuation of N is nonzero modulo six. These two genus-31 curves have points at every completion by the independent local certificates, and no rational point. [Exact quotient computations](quotient.py) · [PARI results](log.jsonl) · [Boundary and planted controls](verification.txt)

Run python3 quotient.py with PARI/GP installed, followed by python3 verify.py. The second script directly checks both projection identities on three known rational triples, including a nonintegral difference coordinate.
