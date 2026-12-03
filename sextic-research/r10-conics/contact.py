"""Four sixth powers of binary quadratics in characteristic seven at a conjugate root pair."""
from itertools import product,combinations_with_replacement
from collections import defaultdict
p=7
def rem(v):
    # modulus (x^2+1)^5
    f=[1,0,5,0,10,0,10,0,5,0,1]
    v=v[:]
    for i in range(len(v)-1,9,-1):
        a=v[i]
        for j,c in enumerate(f):v[i-10+j]=(v[i-10+j]-a*c)%7
    return tuple((v+[0]*10)[:10])
def power(f):
    a=[1]
    for _ in range(6):
        v=[0]*(len(a)+2)
        for i,x in enumerate(a):
            for j,y in enumerate(f):v[i+j]=(v[i+j]+x*y)%7
        a=v
    return rem(a)
reps=[(0,0,0)]+[v for v in product(range(7),repeat=3) if any(v) and next(x for x in v if x)==1]
d=defaultdict(list)
for i,j in combinations_with_replacement(range(len(reps)),2):
    a,b=power(reps[i]),power(reps[j]);d[tuple((x+y)%7 for x,y in zip(a,b))].append((i,j))
solutions=set()
for k,pairs in d.items():
    q=tuple(-x%7 for x in k)
    for a in pairs:
        for b in d.get(q,[]):solutions.add(tuple(sorted(a+b)))
print(len(reps),'quadratics up to scalars including zero;',len(solutions),'unordered contact multisets')
from collections import Counter
types=Counter(sum(reps[i] not in [(1,0,1),(0,0,0)] for i in row) for row in solutions)
print(types)
for t in sorted(solutions):
    if any(reps[i] not in [(1,0,1),(0,0,0)] for i in t):
        print([reps[i] for i in t]);break
