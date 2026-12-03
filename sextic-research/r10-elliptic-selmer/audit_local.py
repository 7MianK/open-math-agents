"""Independent congruence and polynomial-gcd audit of the fixed-sum exclusions."""
from functools import cache
import json
import subprocess
import sys
from sympy.polys.galoistools import gf_gcd,gf_pow_mod,gf_sub
from sympy.polys.domains import ZZ
from sieve import ROOT,GP


@cache
def sixth(q):
    return {pow(t,6,q) for t in range(q)}


@cache
def image(a,b,p,m):
    out=set()
    for c,h in [(c,1) for c in range(m)]+[(1,h) for h in range(0,m,p)]:
        # Evaluate f by the binomial formula expanded independently.
        poly=(a*h)**6+15*(a*h)**4*c*c+15*(a*h)**2*c**4+c**6+32*(b*h)**6
        out.add(poly%m)
    return out


@cache
def no_affine_root(a,b,p):
    f=[1,0,15*a*a,0,15*a**4,0,a**6+32*b**6]
    f=[v%p for v in f]
    x=[1,0]
    xp=gf_pow_mod(x,p,f,p,ZZ)
    gcd=gf_gcd(f,gf_sub(xp,x,p,ZZ),p,ZZ)
    return gcd==[1]


def verify(name="family-local.json"):
    r=json.loads((ROOT/name).read_text())
    a,b=r['a'],r['b']
    ns=[json.loads(line)[0] for line in (ROOT.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
    assert len(ns)==437
    excluded=set()
    ps=sorted({p for p,q,ix in r['eliminations']})
    proc=subprocess.run([GP,'-fq'],input=f'print(vector({len(ps)},i,isprime({ps}[i])));\n',capture_output=True,text=True)
    assert not proc.stderr and json.loads(proc.stdout)==[1]*len(ps)
    for ix,(p,q,removed) in enumerate(r['eliminations']):
        q0=q
        while q0%p==0:q0//=p
        assert q0==1
        for i in removed:
            assert i not in excluded and 0<=i<len(ns)
            n=ns[i];k=32*n
            if ix<r['generic_test_count']:
                while k%(p**6)==0:k//=p**6
                assert image(a,b,p,q).isdisjoint({k*v%q for v in sixth(q)}),(i,p,q)
            else:
                vp=0
                while k%p==0:k//=p;vp+=1
                assert vp%6 and no_affine_root(a,b,p),(i,p,q)
            excluded.add(i)
    assert set(range(len(ns)))-excluded==set(r['survivors'])
    print(len(excluded),'of',len(ns),'have exact local exclusions; remaining',r['survivors'])
    print(len(ps),'proven prime moduli; projective residue charts and gcd(f,x^p-x) checked')
if __name__=='__main__':verify(*sys.argv[1:])
