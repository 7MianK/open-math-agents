#!/usr/bin/env python3
"""Count points of good reductions of both primary curves."""
from math import gcd, isqrt
ds=[2151771492814298437800505981738994544673,33401102435885368531191084049964231926544809]
for d in ds:
    assert d>0 and isqrt(d)**2!=d and gcd(d,35)==1
    orders=[1+sum((y*y-x**3+d*x*x-d*d*x) % p==0
                  for x in range(p) for y in range(p)) for p in (5,7)]
    assert orders in ([4,8],[8,8])
    print(d,orders)
