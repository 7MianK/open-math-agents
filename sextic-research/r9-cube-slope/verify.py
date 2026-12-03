"""Cross-check the finite-field models against integer residues and independent rational sums."""
import json,math
from fractions import Fraction as F
from pathlib import Path
from sympy import primerange
from catalogue import extract
from controls import mult,shape,add
from build import build
from run import source
from mw_sieve import orbit,on_field,add as addp
from free_scale import admissible,rankone,ranktwo
from local_scale import masks

ROOT=Path(__file__).parent

def main():
    rows=json.loads((ROOT/'catalogue.json').read_text())['curves']
    assert extract(c['row'] for c in rows)==rows
    jobs=json.loads((ROOT/'jobs.json').read_text());assert build()==jobs
    goodrows=[j for j in jobs if j['tag']=='catalogue' and j['rank']>0]
    for j in goodrows:
        d=j['d'];P=tuple(F(*x) for x in j['points'][0])
        for k in range(1,8):
            pt=mult(P,k);A,B,C=shape(d,pt)
            for p in (5,7,13,19,31,37):
                if d%p==0:continue
                q=None;r=on_field(j['points'][0],p)
                for _ in range(k):q=addp(q,r,p)
                x,y,z=(1,-1,0) if q is None else (36*d+q[1],36*d-q[1],6*q[0])
                assert (A*y-B*x)%p==(A*z-C*x)%p==(B*z-C*y)%p==0
    for p in primerange(5,104):
        s=[n for n in range(1,p+1)]
        t=admissible(p,s);pw={pow(i,6,p) for i in range(p)}
        for a in range(p):
            for i,N in enumerate(s):
                direct=(a==0 or (-a)%p in pw) if N%p==0 else (
                    a==0 or (-a)%p in pw or any((N-a*u)%p in pw for u in pw))
                assert bool(t[a] & (1<<i))==direct
    a=json.loads((ROOT/'controls.json').read_text())
    j=next(q for q in goodrows if q['d']==6)
    assert rankone(j,[a[-1]['target']],5040,3000)['survive']==1
    j=next(q for q in goodrows if q['d']==19)
    assert ranktwo(j,[a[-2]['target']],420,3000)['survive']==1
    m=json.loads((ROOT/'mw-results.json').read_text());r2=json.loads((ROOT/'rank2-420.json').read_text())
    assert all(x['survive']==0 for curve in m['curves'] for x in curve['scales'])
    assert all(x['survive']==0 for x in r2['scales'])
    R=[json.loads(line) for line in (ROOT/'results.jsonl').read_text().splitlines()]
    assert [(r['tag'],r['name']) for r in R]==[(j['tag'],j['name']) for j in jobs]
    assert all(r['stats'][5:]==[0,0,0] and not r['hits'] for r in R)
    for j,r in zip(jobs,R):
        if not r['example']:continue
        coeff,ti,A,B,C=r['example']
        Q=None
        for n,P in zip(coeff,j['points']):
            Q=add(Q,mult(tuple(F(*x) for x in P),n))
        assert shape(j['d'],Q)==(A,B,C)
    local=json.loads((ROOT/'local-scale.json').read_text())
    free={row['d']:int(row['surviving_mask'],16) for row in json.loads((ROOT/'free-scale.json').read_text())}
    for row in local:
        v=free[row['d']]
        for p,k,m in row['masks']:v &= int(m,16)
        assert v==int(row['surviving_mask'],16)
    for d,n in ((6,a[-1]['target']),(19,a[-2]['target'])):
        for p,k,m in local[0]['masks']:assert masks(p,k,d,[n])==1
    assert sum(437-v['joint_survive'] for v in local)==4308
    print('OK: stored tables, all recorded finite sample points, rational reductions, field cosets, planted rank-one and rank-two unrestricted-scale controls.')
if __name__=='__main__':main()
