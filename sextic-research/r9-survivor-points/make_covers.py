#!/usr/bin/env python3
from pathlib import Path
from itertools import product
from math import prod
from sympy import factorint,nthroot_mod
import json
from pari_ranks import rows
ROOT=Path(__file__).resolve().parent
def covers(d,kept):
    ds=factorint(d)
    forms=set()
    for g in kept:
        coeff=[1,1,1]
        for p,e in ds.items():
            n=0
            while g%p==0:
                g//=p;n+=1
            vals=[0,2*n%3,(e+n)%3]
            most=next(x for x in vals if vals.count(x)==2)
            single=next(i for i,x in enumerate(vals) if x!=most)
            assert (vals[single]-most)%3==e
            coeff[single]*=int(p**e)
        assert prod(coeff)==d
        forms.add(tuple(sorted(coeff)))
    return sorted(forms)
if __name__=='__main__':
    loc={(r['a'],r['b']) for f in (ROOT.parent/'r9-slope-map').glob('everywhere-*-*.json')
         if (r:=json.loads(f.read_text()))}
    el={r['c']:int(r['output'][1].split(',')[1]) for r in map(json.loads,(ROOT/'pari-3s.jsonl').read_text().splitlines())}
    jobs=[]
    for r in json.loads((ROOT/'isogeny.json').read_text()):
        if not min(el[r['d']],r['rank_upper']):continue
        group='local' if (r['a'],r['b']) in loc else 'other'
        for A,B,C in covers(r['d'],r['rational_kept']):
            roots=[int(v) for v in nthroot_mod(-B*pow(A,-1,C)%C,3,C,all_roots=True)]
            if roots:jobs.append([group,r['d'],A,B,C,roots])
    (ROOT/'covers.json').write_text(json.dumps(jobs,separators=(',',':'))+'\n')
    for g in ('local','other'):
        lines=[' '.join(map(str,[d,A,B,C,len(rs),*rs])) for t,d,A,B,C,rs in jobs if t==g]
        (ROOT/(g+'-covers.txt')).write_text('\n'.join(lines)+'\n')
        print(g,'curves',len(lines))
