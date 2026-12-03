# A search from admissible primitive triangles

For a primitive right triangle with side product $P$, take the positive cube-free part $k$ of $P$. We seek $H=kt^3$ for positive integer $t$, together with three positive bases $c,d,e$ such that $c^6+d^6+e^6=3H^2$. Such a point constructs a solution of the original problem by rational scaling and clearing denominators.

We enumerated primitive Euclidean parameters $1\le n<m\le18{,}000$. The positive valuations of the product at 2, 3 and 7 must be multiples of three. This permits congruence-based enumeration modulo 27 and 343. At each of the primes 7, 31, 67, 79, 139 and 223 the ternary sum of sixth powers has no nontrivial zero over the residue field. Thus no such prime can divide $H$ of a primitive three-base shape, and the unit part of $3P^2$ must be representable by three sixth powers there. The generator checks these and other small-prime constraints, including mandatory prime divisors of $t$ when an unscaled nonzero target cannot be represented. It retains 177 cube classes within the target height ceiling $H\le325000^3$.

A fixed list of height cutoffs selects 268 distinct values of $H$ from these classes as specified in [admissible.py](admissible.py). For every one of these values the integer search covers all possible positive primitive shapes, including repetitions. It checked 2,822,845 possible largest bases and made 145,604 exact pair searches. No point was found. The planted point $5^6+17^6+43^6=3\cdot45991^2$ was recovered separately. The search samples $t$ and leaves other heights open.

From this directory use Python 3, SymPy and a C++17 compiler with unsigned 128-bit integers:

```sh
python3 admissible.py
g++ -O3 -std=c++17 -Wall -Wextra search.cpp -o search
./search admissible.txt
```
