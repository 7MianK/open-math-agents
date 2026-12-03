"""All finite-place solubility of the pointed diagonal sextic."""
from itertools import combinations,product
from collections import Counter
from functools import cache
from transfer import ROOT
from tangent_sweep import factors,GP,descent
from math import gcd
from sympy import primerange
import json
def ordunit(x,p):
    e=0
    while x%p==0:x//=p;e+=1
    return e,x
@cache
def powers(p):return {pow(i,6,p) for i in range(1,p)}
def soluble(K,L,p):
    pairs=[ordunit(v,p) for v in (K,L,-1)];M={2:8,3:9}.get(p,p)
    for j in {e%6 for e,u in pairs}:
        offsets=[(e-j)%6 for e,u in pairs]
        at=[i for i,d in enumerate(offsets) if d==0]
        if len(at)<2:continue
        if p in (2,3):
            choices=[[0,u*pow(p,v,M)%M] for (_,u),v in zip(pairs,offsets)]
            for cs in product(*choices):
                if sum(cs)%M==0 and any(cs[i]%p for i in at):return True
        elif len(at)==2:
            a,b=[pairs[i][1]%p for i in at]
            if pow(-a*pow(b,-1,p)%p,(p-1)//gcd(6,p-1),p)==1:return True
        elif p>400:return True
        else:
            u,v,w=[z%p for _,z in pairs];ss={0}|powers(p)
            # Any affine patch: normalize the first nonzero variable to 1.
            if any((-u-v*y)*pow(w,-1,p)%p in ss for y in ss):return True
            if -v*pow(w,-1,p)%p in ss:return True
    return False
def run():
    rr=[json.loads(l) for l in (ROOT/'certificate.jsonl').read_text().splitlines() if '"orbit"' in l]
    ns={s[a] for s in rr for a in ('K','L')};ff=factors(ns);ps=set(primerange(2,401))|{p for d in ff.values() for p in d}
    descent.certify_primes(GP,ps)
    out=[];cnt=Counter()
    for s in rr:
        K,L=s['K'],s['L'];pp=sorted(set(primerange(2,401))|set(ff[K])|set(ff[L]))
        bad=[p for p in pp if not soluble(K,L,int(p))]
        out.append([s['source'],s['abc'],K,L,bad]);cnt['everywhere' if not bad else 'extra obstruction']+=1
    (ROOT/'local-full.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(dict(cnt),'first survivors',[r[1] for r in out if not r[-1]][:8])
if __name__=='__main__':run()
