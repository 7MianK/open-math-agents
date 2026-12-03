"""Small, exact arithmetic checks behind the denominator descent."""
from math import gcd
n=179
assert all(n%p for p in range(2,14))
assert (2**3+9**3+16**3,2*((2*9)**3+(2*16)**3+(9*16)**3))==(4833,6049168)
assert (4833,9666*27)==(n*27,2*3**6*n)
assert len({pow(v,3,n) for v in range(n)})==n
assert 6049168%9==7
units=[v for v in range(9) if v%3]
assert {v**6%9 for v in units}=={1}
assert {4*v**3%9 for v in units}=={4,5}
assert {d*v**12%9 for d in (1,179**2) for v in units}=={1}
for a in range(9):
    for b in range(9):
        if a%3 and (a-b)%3==0:
            assert (a*a+a*b+b*b)%9==3
for a in range(13):
    for b in range(13):
        assert 4*(a*a+a*b+b*b)==3*(a+b)**2+(b-a)**2
print("All residue and coefficient checks passed.")
