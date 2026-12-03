"""Cross-check complete reduced-basis boxes with a direct square enumeration."""
from math import gcd
from cubic_lattice import vectors
checks=0
for m in range(1,56):
    for r in range(m):
        for h in (1,7,24):
            direct={(i,j) for j in range(1,h+1) for i in range(-h,h+1) if (i-r*j)%m==0 and gcd(i,j)==1}
            found=list(vectors(m,r,h))
            assert len(found)==len(set(found)) and set(found)==direct,(m,r,h)
            checks+=1
print(checks,'lattice/box pairs matched brute force, including skew bases and boundary points')
