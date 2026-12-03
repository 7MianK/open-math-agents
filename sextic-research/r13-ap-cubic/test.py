from search import *
from math import gcd,prod
for d,z in [(1,2),(1,3),(2,3),(2,5),(3,7),(1,8346),(15473,42459)]:
    H=(z-d)**6+z**6+(z+d)**6
    n=prod(p**(e%6)for p,e in factorint(H).items());assert gcd(d,z)==1 and H%n==0
    print(screen({'N':n,'FAB':[d,z,-1]},ctrl=[d,z]),flush=True)
