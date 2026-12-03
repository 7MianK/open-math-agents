"""The two symmetric Mordell projections on a sum of two sixth powers."""
import sys,json
from pathlib import Path
from sympy import primerange
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'r10-ratio-covers'))
from coupled import generate,tworoot
for u,v,fac,R,Rbig in json.loads((here/'gaussian.json').read_text()):
    path=here/f'self-coupling-{u}-{v}.json'
    E=generate([0,0,R**3]) if not path.exists() else json.loads(path.read_text())['E']
    dim=len(E['covers']); masks=range(1<<dim); live={(a,b) for a in masks for b in masks};steps=[]
    for p in primerange(5,2001):
        if R%p==0:continue
        bb=tworoot.local_basis(E,p)
        if bb is None:continue
        lbl,roots,points=bb
        def signature(x):return tworoot.signature(x,roots,E['model'],p)
        ss={R*t**6%p for t in range(p)}
        opts=set()
        for c in range(p):
            if (pow(c,6,p)+1)%p in ss:
                opts.add((signature(R*c*c%p),signature(R*pow(c,-2,p)%p if c else None)))
        if 1 in ss:opts.add((0,signature(0)))
        good={(a,b) for a,b in live if (lbl[a],lbl[b]) in opts}
        if good!=live:steps.append([int(p),sorted(good)])
        live=good
        if not live:break
    path.write_text(json.dumps(dict(E=E,steps=steps,remaining=sorted(live)),separators=(',',':'))+'\n')
    print(u,v,'2-Selmer dimension',dim,'used primes',[(p,len(s)) for p,s in steps],'remaining',sorted(live),flush=True)
