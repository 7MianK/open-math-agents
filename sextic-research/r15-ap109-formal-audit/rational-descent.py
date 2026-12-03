"""Check a split conic and the ramification residue of its rational-parameter class."""
from fractions import Fraction
from identities import minus, mult, readbase, sx

a = (-767, -3438, -121)
b = (0, 2, 0)
s = (
    Fraction(109429238787243716304835868117263337825, 2),
    Fraction(271609323869038847781601527533881785021),
    Fraction(127038165152836469526709075368029160183),
)
t = (
    Fraction(3312412910649874496465007602685477277, 2),
    Fraction(16443178094035400044776546923571238775, 2),
    Fraction(3845433478849895360660355464114231523),
)
assert minus(mult(s, s), mult(a, mult(t, t))) == b
u, v = readbase()
num = minus(mult(b, v), mult(s, u))
den = sx(minus(u, mult(s, v)), 2)
assert any(num[i] * den[j] != num[j] * den[i] for i, j in [(0, 1), (0, 2), (1, 2)])

def reduce_at_root(coefficients, p, theta):
    value = sum(Fraction(c) * theta**i for i, c in enumerate(coefficients))
    return value.numerator * pow(value.denominator, -1, p) % p

N = 16829761372931924273
p, theta = 13, 2
assert (theta**3 + 30*theta**2 + 60*theta + 12) % p == 0
assert (3*theta**2 + 60*theta + 60) % p != 0
rho = reduce_at_root(num, p, theta) * pow(reduce_at_root(den, p, theta), -1, p) % p
a0 = reduce_at_root(a, p, theta)
G = ((1-rho)**6 + 1 + (1+rho)**6) * pow(N, -1, p) % p
ratio = G * pow(a0, -1, p) % p
assert (rho, a0, G, ratio, pow(ratio, 6, p)) == (5, 11, 12, 7, 12)
print("Exact norm identity; root generates K; at (13,theta-2): rho=5, a=11, G=12, G/a=7 is nonsquare.")
