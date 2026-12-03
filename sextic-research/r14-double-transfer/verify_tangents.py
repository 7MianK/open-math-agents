"""Exact tangent, quartic, elliptic and pencil identities, with finite group checks."""
import json
from math import gcd

from sympy import symbols, factor, diff, simplify


def run():
    w, u, v, y, s = symbols("w u v y s")
    L = (1 - w) / (1 + 2 * w)
    K = 1 + L
    A, B = K*w**3, L*(w+1)**3
    assert simplify(A + B) == 1
    X = w*(A + 2*B)/(A-B)
    Y = -(w+1)*(2*A+B)/(A-B)
    assert factor(K*X**3 + L*Y**3 - 1) == 0
    product = u*(u**4-2*u**3-8*u-2)/(2*u**2-2*u-1)**2
    assert factor(X*Y - product.subs(u, w*(w+1))) == 0

    quartic = y*y + 2*u**4 - 4*u**3 - 16*u - 4
    quadratic = (v*v+2)*u*u + (8*v-4)*u + 16+4*v
    assert factor(quartic.subs(y, 2+4*u+v*u*u) - u*u*quadratic) == 0
    X, Y = -v-1, (2*(v*v+2)*u+8*v-4)/4
    assert factor(Y*Y-X*(X*X+3*X+9) - (v*v+2)*quadratic/4) == 0

    bad_mod8 = sorted({(-a**4+2*a**3*b+8*a*b**3+2*b**4) % 8
                       for a in range(8) for b in range(8) if gcd(gcd(a,b), 2)==1})
    assert bad_mod8 == [2,3,7]
    orders = {p: 1 + sum((y*y-x*(x*x+3*x+9)) % p == 0
                          for y in range(p) for x in range(p)) for p in (5,7)}
    assert orders == {5:4, 7:8}
    xs = []
    for x0, y0 in [(0,0), (3,9), (3,-9)]:
        v0 = -x0-1
        q, r = divmod(4*y0-8*v0+4, 2*(v0*v0+2))
        assert r == 0
        xs.append(q)
    assert xs == [2,2,0]

    U, W, T = symbols("U W T")
    F = U**3+s*W**3+(s-1)*T**3
    o = {U:1, W:-1, T:1}
    S = {U:1-2*s, W:2-s, T:1+s}
    tangent = sum(diff(F,z).subs(o)*z for z in (U,W,T))/3
    assert simplify(F.subs(o)) == simplify(F.subs(S)) == simplify(tangent.subs(S)) == 0
    assert simplify((U-W+T).subs(S)) == 0 and (U-W+T).subs(o) == 3
    # On the line containing S, the other two intersection points are constant.
    assert factor(F.subs(T,W-U) + (U**2-U*W+W**2)*(U*s-2*U-2*W*s+W)) == 0
    base = {(i,j) for i in range(3) for j in range(3)}
    orbits = {frozenset({(i,j),(-i%3,-j%3)}) for i,j in base}
    assert sorted(map(len,orbits)) == [1,2,2,2,2]
    return dict(mod8=bad_mod8, good_reduction_orders=orders, quartic_u_values=xs,
                base_point_orbits=sorted(map(len,orbits)))


if __name__ == "__main__":
    print(json.dumps(run()))
