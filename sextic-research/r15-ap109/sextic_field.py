"""Good degree-one reductions over the six embeddings of the splitting field."""
from itertools import permutations
from math import gcd
from torsion import D, N, f, g, gp

orders = {}
for p in [43, 47]:
    assert N * D % p
    roots = [r for r in range(p) if f(r) % p == 0]
    assert len(roots) == 3
    group_orders = []
    for i, j, k in permutations(roots):
        ci, cj, ck = [g(r) * pow(gp(r), -1, p) % p for r in (i, j, k)]
        B = -ci**3 * cj**2 * ck % p
        assert B
        count = 1
        for x in range(p):
            rhs = (x**3 + B) % p
            count += 1 if rhs == 0 else 2 if pow(rhs, (p-1)//2, p) == 1 else 0
        group_orders.append(count)
    orders[p] = gcd(*group_orders)
    print(p, roots, group_orders, orders[p])
assert orders[43] == 1 and orders[47] % 43
