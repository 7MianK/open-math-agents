"""Exact arithmetic for mixed sections, square recovery and group-law controls."""

from fractions import Fraction as Q
from math import gcd, isqrt, lcm


def on_cubic(x, y):
    k = x**3 + y**3
    if k == 0:
        raise ValueError('singular fibre')
    p = (12*k/(x+y), 36*k*(x-y)/(x+y))
    assert p[1]**2 == p[0]**3 - 432*k*k
    return k, p


def to_cubic(p, k):
    if p is None or not p[0]:
        return None
    x, y = p
    pair = ((36*k+y)/(6*x), (36*k-y)/(6*x))
    assert sum(v**3 for v in pair) == k
    return pair


def add(a, b):
    if a is None:
        return b
    if b is None:
        return a
    x, y = a
    z, w = b
    if x == z and y == -w:
        return None
    slope = 3*x*x/(2*y) if a == b else (y-w)/(x-z)
    new_x = slope*slope-x-z
    return new_x, slope*(x-new_x)-y


def multiply(n, a):
    if n < 0:
        return multiply(-n, (a[0], -a[1]))
    out = None
    while n:
        if n & 1:
            out = add(out, a)
        a = add(a, a)
        n //= 2
    return out


def seed(s):
    t = 6*s*s
    h = (1-t**3)/(6*s)
    k, p = on_cubic(Q(1), t*t)
    k2, q = on_cubic(t+h, t-h)
    assert k == k2
    return t, k, p, q


def square(value):
    if value <= 0:
        return False
    return isqrt(value.numerator)**2 == value.numerator and isqrt(value.denominator)**2 == value.denominator


def compress(f, e, xy, zw):
    if not 0 < e < f or min(*xy, *zw) <= 0:
        return None
    assert sum(v**3 for v in xy) == f**3 + e**3
    assert sum(v**3 for v in zw) == f**3 - e**3
    products = [x*z for x in xy for z in zw]
    assert sum(v**3 for v in products) + e**6 == f**6
    if not all(map(square, products)):
        return None
    bases = [Q(isqrt(v.numerator), isqrt(v.denominator)) for v in products] + [e, f]
    den = lcm(*(b.denominator for b in bases))
    values = [int(den*b) for b in bases]
    g = gcd(*values)
    values = tuple(v//g for v in values)
    assert min(values)>0 and sum(v**6 for v in values[:5]) == values[5]**6
    return values


def mixed(s, a, b, n):
    t, k, p, q = seed(s)
    pair = to_cubic(add(multiply(a, p), multiply(b,q)), k)
    if pair is None or min(pair) <= 0 or pair[0] == pair[1]:
        return None
    f,e = sorted(pair, reverse=True)
    k2, q2 = on_cubic(f, -e)
    zw = to_cubic(multiply(n, q2), k2)
    if zw is None or min(zw) <= 0:
        return None
    return (f,e), zw, compress(f,e,(Q(1),t*t),zw)


def evidence():
    s=Q(1)
    _,k,p,q=seed(s)
    assert k==46657 and add(p,p)[0]==Q(20170956,1225) and add(q,q)[0]==Q(2338122241,184900)
    print('s=1 mixed section non-torsion checks:', add(p,p)[0], add(q,q)[0])
    # A nontrivial positive local group-law control. This is the usual second
    # tangent intersection on a plane cubic after negating by swapping coordinates.
    for x,y in [(Q(1),Q(4)),(Q(55,54),Q(-17,54)),(Q(7,5),Q(3,8))]:
        k,p=on_cubic(x,y)
        den=x**3-y**3
        tangent=(-y*(2*x**3+y**3)/den, x*(x**3+2*y**3)/den)
        assert to_cubic(add(p,p),k)==tangent
    print('three plane-cubic tangent checks passed')
    # Planted square recovery for the two cubic factors without fixing endpoints.
    left = (Q(1),Q(4)); right=(Q(9),Q(16))
    roots = [isqrt((x*y).numerator) for x in left for y in right]
    assert roots==[3,4,6,8]
    assert sum(x**6 for x in roots)==sum(x**3 for x in left)*sum(y**3 for y in right)
    print('positive product recovery:', roots)
    for case in [(Q(1,3),0,1,2),(Q(2,3),1,1,5),(Q(1,3),-2,1,3),(Q(2,5),2,1,3)]:
        result=mixed(*case)
        if result:
            (f,e),zw,w=result
            assert not w
            print('positive generated point', 'parameter', str(case[0]), 'indices',case[1:],
                  'endpoints',str(f),str(e),'second cubic',str(zw[0]),str(zw[1]),
                  'square flags',tuple(map(square,zw)))


if __name__=='__main__':
    evidence()
