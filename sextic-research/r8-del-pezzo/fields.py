from pathlib import Path
import json
from math import gcd,isqrt,prod
root=Path(__file__).resolve().parent.parent
rows=json.loads((root/'two-linear/five-million.json').read_text())['rows']
f={n:dict(zip(ps,es)) for n,ps,es in map(json.loads,(root/'ternary-brauer-r8/factors.jsonl').read_text().splitlines())}
masks={n:(p,points) for n,p,points in map(json.loads,(root/'ternary-brauer-r8/masks.jsonl').read_text().splitlines())}
assert len(f)==len(masks)==len(rows)==437
for F,A,B,N in rows:
    assert (F**6-A**6-B**6)==42**6*N and gcd(A,B)==1 and F==A+B
    assert isqrt(N)**2!=N
    assert prod(p**e for p,e in f[N].items())==N
    assert any(p>7 and gcd(e,6)==1 for p,e in f[N].items())
    p,local=masks[N]
    assert p>3 and f[N][p]%2
    signs=set()
    for v,r in local:
        assert 0<v<p and 0<r<p and (1+pow(v,6,p)+pow(r,6,p))%p==0
        vals=[pow(t,(p-1)//2,p) for t in (1+v*v,1+r*r,v*v+r*r)]
        assert all(x in (1,p-1) for x in vals)
        signs.add(tuple(vals))
    assert len(signs)==8
print('437 residual identities, nonsquare coefficients, prime-valuation field tests and simultaneous local masks independently replayed.')
