"""The 3-adic branch condition independent of the cubic-field descent."""
from itertools import permutations
q=3**6
squares={j*j%q for j in range(0,q,3)}
roots={j*j%q for j in range(q) if pow(j,6,q)==1}
W={20450*w%q for w in squares}
A=[b**4 for b in [4,5,3]]
valid=set()
for f,a,b in permutations(range(3)):
    for unit in roots:
        if any((A[f]-A[a]*unit-A[b]*v)%q in W for v in squares):
            valid.add(f+1)
            break
assert valid=={2}
print(sorted(valid))
