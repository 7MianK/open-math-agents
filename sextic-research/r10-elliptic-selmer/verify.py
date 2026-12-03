"""Independent source-point enumeration and finite group cosets at the certificate primes."""
import json
from pathlib import Path

from sieve import ROOT,check_polynomials


def add(P,Q,p,model):
    a2,a4,a6=model
    if P is None:return Q
    if Q is None:return P
    x,y=P;xx,yy=Q
    if x==xx:
        if (y+yy)%p==0:return None
        slope=(3*x*x+2*a2*x+a4)*pow(2*y,-1,p)%p
    else:slope=(yy-y)*pow(xx-x,-1,p)%p
    xp=(slope*slope-a2-xx-x)%p
    return xp,(slope*(x-xp)-y)%p

def evalp(poly,t,p):
    return sum(a*pow(t,i,p) for i,a in enumerate(poly))%p

def group(M,p,cv,hints):
    a2,a4,a6=M
    points={None}
    ordinates={}
    for y in range(p):ordinates.setdefault(y*y%p,[]).append(y)
    for x in range(p):
        points.update((x,y) for y in ordinates.get((x**3+a2*x*x+a4*x+a6)%p,[]))
    doubles={add(P,P,p,M) for P in points}
    labels=[None]
    for (H,A,B),(t,y) in zip(cv,hints,strict=True):
        assert y%p and (y*y-evalp(H,t,p))%p==0
        x0=evalp(A,t,p)*pow(y,-2,p)%p
        y0=evalp(B,t,p)*pow(y,-3,p)%p
        assert (x0,y0) in points
        labels.extend([add(Q,(x0,y0),p,M) for Q in labels])
    cosets=[{add(L,V,p,M) for V in doubles} for L in labels]
    return points,cosets

def finite(r,rec):
    a,b,n,d=(r[k] for k in ('a','b','N','d'))
    p=rec['p'];k=32*n;q=a**6+32*b**6
    groups=[group(cv['model'],p,cv['covers'],hints) for cv,hints in zip(r['curves'],rec['local_points'])]
    squares={x*x%p for x in range(p)}
    local=[]
    for c,h in [(i,1) for i in range(p)]+[(1,0)]:
        gu=a*a*(a*a*h*h+3*c*c)**2+32*b**6*h**4
        if d is not None and d*gu%p not in squares:continue
        for z in range(p):
            if ((c+a*h)**6+(c-a*h)**6+64*(b*h)**6-2*k*z**6)%p: continue
            xx=k*c*c;yy=k*k*z**3
            P=(xx*pow(h,-2,p)%p,yy*pow(h,-3,p)%p) if h else None
            Q=(k*q*h*h*pow(c,-2,p)%p,q*yy*pow(c,-3,p)%p) if c else None
            assert P in groups[0][0] and Q in groups[1][0]
            local.append(((c,h,z),P,Q))
    allowed=[]
    for i,first in enumerate(groups[0][1]):
        for j,second in enumerate(groups[1][1]):
            if any(P in first and Q in second for _,P,Q in local):allowed.append([i,j])
    assert sorted(allowed)==sorted(rec['allowed']),(p,allowed,rec)
    planted=[]
    if n==277833 and (a,b)==(7,8):
        for xyz,P,Q in local:
            if xyz==((-3)%p,1,1):
                planted=[[i,j] for i,cs in enumerate(groups[0][1]) for j,ds in enumerate(groups[1][1]) if P in cs and Q in ds]
        assert [3,1] in planted
    return dict(p=p,source_points=len(local),allowed=allowed,planted=planted,
                c_h=sorted(set((coords[0],coords[1]) for coords,P,Q in local)),
                each_separately=[[i for i,coset in enumerate(cosets) if any(t[j+1] in coset for t in local)]
                                 for j,(_,cosets) in enumerate(groups)])

def check(fn):
    data=json.loads((ROOT/fn).read_text())
    for curve in data['curves']:
        assert all(cert in (0,1) for _,cert in curve['fields'])
        check_polynomials(curve['model'],curve['covers'])
    sizes=[2**len(cv['covers']) for cv in data['curves']]
    global_labels={(i,j) for i in range(sizes[0]) for j in range(sizes[1])}
    records=[]
    for rec in data['used']:
        records.append(finite(data,rec))
        global_labels.intersection_update(map(tuple,rec['allowed']))
        assert sorted(global_labels)==list(map(tuple,rec['remaining']))
    assert sorted(global_labels)==list(map(tuple,data['remaining']))
    return records

def main():
    outputs={f:check(f) for f in ['seed3.json','seed3-fixed-field.json','control.json']}
    assert 2**6+5**6+8**6==277833
    assert (7-3)**6+(7+3)**6+64*8**6==64*277833
    planted_intersection=set.intersection(*(set(map(tuple,row['planted'])) for row in outputs['control.json']))
    assert planted_intersection=={(3,1)}
    for fn in list(sorted(ROOT.glob('seed-*.json')))+list(sorted(ROOT.glob('fixed-*.json'))):
        outputs[fn.name]=check(fn.name)
    (ROOT/'audit.json').write_text(json.dumps(outputs,separators=(',',':'))+'\n')
    print('Audited',len(outputs),'rows with exhaustive finite group arithmetic and the planted label',planted_intersection)

if __name__=='__main__':main()
