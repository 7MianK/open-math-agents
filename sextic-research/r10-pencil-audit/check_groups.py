"""Compute discriminants, point counts and transitive subgroups of C2 wr S3."""
from collections import Counter, deque
from fractions import Fraction
from itertools import permutations, product
from sympy import discriminant, factor, symbols

s, c, u = symbols('s c u')
G = u**3 + 15*s**2*u**2 + 15*s**4*u + s**6 + 32
A = G.subs(u, c**2)
print('cubic discriminant', factor(discriminant(G, u)))
print('sextic discriminant', factor(discriminant(A, c)))
print('elliptic point counts',[(p,1+sum((y*y-x**3-27)%p==0 for x in range(p) for y in range(p))) for p in (5,7)])

W = [tuple(2*blocks[i//2]+(i%2 ^ signs[i//2]) for i in range(6))
     for blocks in permutations(range(3)) for signs in product(range(2), repeat=3)]
ID = tuple(range(6))
mul = {(a,b):tuple(a[j] for j in b) for a in W for b in W}
def generate(gens):
    visit = {ID}
    queue = deque([ID])
    while queue:
        a = queue.popleft()
        for b in gens:
            c = mul[a,b]
            if c not in visit:
                visit.add(c)
                queue.append(c)
    return frozenset(visit)
H0 = generate(())
subgroups = {H0: ()}
queue = deque([H0])
while queue:
    H = queue.popleft()
    for w in W:
        if w in H:
            continue
        generators = (*subgroups[H], w)
        J = generate(generators)
        if J not in subgroups:
            queue.append(J)
            subgroups[J] = generators
counts = Counter()
for H in subgroups:
    if len({h[0] for h in H}) != 6:
        continue
    projection = {tuple(h[2*j]//2 for j in range(3)) for h in H}
    if len(projection) != 6:
        continue
    delta = Fraction(sum(any(i==j for i,j in enumerate(h)) for h in H),len(H))
    counts[len(H)//6,delta] += 1
print('kernel order, fixed element proportion, number of subgroups')
for (k,d),nsub in sorted(counts.items()):
    print(k, d, nsub)
assert set(counts)=={(1,Fraction(1,6)),(2,Fraction(1,3)),(4,Fraction(5,12)),(8,Fraction(19,48))}
