#!/usr/bin/env python3
"""Correlate E(Q)/2 images at good primes, without needing Mordell-Weil generators."""
from functools import cache
from pathlib import Path
from subprocess import run
from sympy import primerange
import json
from pari_ranks import N,GP,rows
from lift_points import add
ROOT=Path(__file__).resolve().parent
def covers(d):
    prog=f'E=ellinit([0,{-432*d*d}]); C=ell2cover(E); print(vector(#C,i,[Vecrev(C[i][1]),Vecrev(C[i][2][1]*y^2),Vecrev(C[i][2][2]*y^3)]));\n'
    p=run([GP,'-q','-f','-s','128M'],input=prog,capture_output=True,text=True,check=True)
    if p.stderr:raise RuntimeError(p.stderr)
    return json.loads(p.stdout)
def ev(poly,x,p):
    res=0
    for c in reversed(poly):res=(c+x*res)%p
    return res
def curve_point_representatives(Cs,p,squares,d):
    reps=[];details=[]
    for quart,A,B in Cs:
        for t in range(p):
            q=ev(quart,t,p)
            if q not in squares or not q:continue
            v=squares[q][0]
            # A nonzero v ensures a smooth Hensel lift on the rational 2-cover even at a bad chart.
            x=ev(A,t,p)*pow(v,-2,p)%p
            y=ev(B,t,p)*pow(v,-3,p)%p
            assert (y*y-x**3+432*d*d)%p==0
            reps.append((x,y));details.append([t,v]);break
        else:return None,None
    return reps,details

@cache
def masks(p):
    squares={}
    for y in range(p):squares.setdefault(y*y%p,[]).append(y)
    powers={pow(x,6,p) for x in range(p)}
    return squares,powers

def possible(N,d,a,b,h,Cs,p):
    sq,sixth=masks(p)
    pts=[None]+[(x,y) for x in range(p) for y in sq.get((x*x*x-432*d*d)%p,())]
    twice={add(Q,Q,p) for Q in pts}
    if len(twice)==len(pts):return None
    reps,details=curve_point_representatives(Cs,p,sq,d)
    if reps is None:return None
    sums=[None]
    for P in reps:sums.extend([add(Q,P,p) for Q in sums])
    cosets={};label={}
    for P in pts:
        if P not in label:
            ix=len(cosets);cosets[ix]=P
            for Q in twice:label[add(P,Q,p)]=ix
    assert len(label)==len(pts)
    viable=set()
    n=pow(N,-1,p)
    for P in pts:
        if P is None:s=2
        else:
            X,Y=P
            s=(pow(h*(36*d+Y),6,p)+pow(h*(36*d-Y),6,p)+pow(6*b*X,6,p))%p
        if s*n%p in sixth:viable.add(label[P])
    cand=[i for i,P in enumerate(sums) if label[P] in viable]
    return cand,details

def runrow(row,limit):
    d,a,b,h=row
    Cs=covers(d)
    possible_classes=set(range(1<<len(Cs)));used=[]
    for p in primerange(5,limit):
        p=int(p)
        if (6*d*a*b*h*N)%p==0:continue
        result=possible(N,d,a,b,h,Cs,p)
        if result is None:continue
        local,pts=result
        new=possible_classes.intersection(local)
        if new!=possible_classes:
            used.append(dict(p=p,local_classes=local,specializations=pts,remaining=sorted(new)))
        possible_classes=new
        if not new:break
    return dict(d=d,a=a,b=b,h=h,basis=Cs,used=used,remaining=sorted(possible_classes))
if __name__=='__main__':
    import sys
    local={(r['a'],r['b']) for f in (ROOT.parent/'r9-slope-map').glob('everywhere-*-*.json') if (r:=json.loads(f.read_text()))}
    for row in rows():
        d,a,b,h=row
        if (a,b) not in local:continue
        r=runrow(row,int(sys.argv[1]) if len(sys.argv)>1 else 400)
        print(json.dumps(r,separators=(',',':')),flush=True)
