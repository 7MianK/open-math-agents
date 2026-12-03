"""Count good reductions and check the birational identities over Q."""

from fractions import Fraction
from itertools import product


def rhs(x):
    return x**3 - 27*x*x + 432*x - 1728


def main():
    for p, size in ((5, 3), (7, 9)):
        # Discriminant of the short-integral Weierstrass model is a unit.
        a, b, c = -27, 432, -1728
        discriminant = 16*(a*a*b*b - 4*b**3 - 4*a**3*c - 27*c*c + 18*a*b*c)
        if discriminant % p == 0:
            raise ValueError("bad reduction")
        count = 1 + sum((y*y-rhs(x))%p == 0 for x,y in product(range(p),repeat=2))
        if count != size:
            raise ValueError(f"unexpected size over {p}")
        print(f"#E(F_{p}) = {count}")
    for d, expected in ((1, (6,9)), (2, (6,12)), (4, (6,3))):
        orders = []
        for p in (5,7):
            orders.append(1 + sum((y*y-x**3+432*d*d)%p == 0
                                  for x,y in product(range(p), repeat=2)))
        if tuple(orders) != expected:
            raise ValueError("bad Fermat-curve reduction counts")
        print(f"d={d}: finite-field orders {orders}")
    for s,t in ((0,1),(1,0)):
        X = Fraction(24,1+s+t)
        Y = Fraction(72*(s-t),1+s+t)
        if Y*Y != rhs(X) or (72-3*X+Y)/(6*X) != s or (72-3*X-Y)/(6*X) != t:
            raise ValueError("point verification failed")
        print(f"(s,t)=({s},{t}) maps to (X,Y)=({X},{Y})")


if __name__ == '__main__':
    main()
