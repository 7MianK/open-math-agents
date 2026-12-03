"""Independent positive controls for allocation and the tangent-family polynomial."""
import json
from pathlib import Path
from math import prod,gcd,isqrt
from collections import defaultdict
import sympy as sp
from sieve import load_tables,screen
root=Path(__file__).resolve().parent
rows=[json.loads(line) for line in (root/'sieve-results.jsonl').read_text().splitlines()]
assert len(rows)==len({tuple(sorted(r['shape'])) for r in rows})==5351
# Independently enumerate all primitive shapes through height 350 by the difference of cubes.
bydiff=defaultdict(list)
for a in range(2,351):
    for b in range(1,a): bydiff[a**3-b**3].append((a,b))
small=set()
for pairs in bydiff.values():
    for a,b in pairs:
        for c,d in pairs:
            if a<c and gcd(a,b,c,d)==1:small.add(tuple(sorted((a,b,c,d))))
assert small=={tuple(sorted(r['shape'])) for r in rows if max(r['shape'])<=350}
print('Independent difference-of-cubes check through 350:',len(small))
# For every actual sixth difference, the actual cyclotomic row must survive.
tabs=load_tables();count=0
for f in range(2,36):
    for e in range(1,f):
        if gcd(e,f)>1: continue
        k=f**6-e**6; _,_,passing=screen(sp.factorint(k),*tabs)
        cols=(f-e,f+e,f*f+f*e+e*e,f*f-f*e+e*e)
        reduced=tuple(prod(p**(v%6) for p,v in sp.factorint(i).items()) for i in cols)
        assert reduced in passing;count+=1
print('Original difference-of-sixth-powers positive controls:',count)
print('Primitive quartets, allocations, surviving rows:',len(rows),sum(r['allocations'] for r in rows),sum(len(r['survivors']) for r in rows))
x=sp.symbols('x'); aa=21*x**2+128*x-64; cc=21*x**2-128*x-64; bb=42*x**2-32*x+128; dd=42*x**2+32*x+128
assert sp.expand(aa**3+bb**3-cc**3-dd**3)==0
K=sp.Poly(sum(v**6 for v in (aa,bb,cc,dd)),x,domain=sp.QQ)
assert K.degree()==12 and K.gcd(K.diff()).is_one
assert tuple(v.subs(x,8) for v in (aa,bb,cc,dd))==tuple(256*v for v in (9,10,1,12))
assert K.eval(8)==256**6*2*2258713 and sp.isprime(2258713)
print('Squarefree family polynomial:',K.as_expr())
