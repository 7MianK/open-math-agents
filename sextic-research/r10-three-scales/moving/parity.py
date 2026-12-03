"""Wild local 2-descent characters, with finite-field checks on the allowed cosets."""
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd
import json
from everywhere import ROOT,inputs,val,cube_ratio,norm,pair_examples
from cyclic import allowed
from mw import Curve
from fibres import primes

def nondivisor(row):
    _,_,e,f,sg,*rest=row;t=row[-1]
    x=Fraction(12*t,f-sg*e);y=Fraction(36*t*(f+sg*e),f-sg*e)
    for q in primes(250):
        if 6*t%q==0 or x.denominator%q==0 or y.denominator%q==0:continue
        E=Curve(q,-432*t*t)
        P=(int(x.numerator*pow(x.denominator,-1,q)%q),int(y.numerator*pow(y.denominator,-1,q)%q))
        assert P in E.points
        if all(E.add(Q,Q)!=P for Q in E.points):return q
    return 0

def wild(p,row):
    _,_,e,f,sg,cc,dd,c,d,t=row
    if not cube_ratio(2,t,p):return {0,1}
    c=norm(c,cc,p);d=norm(d,dd,p);k=5 if p==2 else 4
    mod=p**k
    plus=any(cube_ratio(c*x**6+d*y**6,2*t,p) for x,y in pair_examples(p,k,c%mod,d%mod).values())
    yv=val(f+sg*e,p)-val(f-sg*e,p)
    if p==3:ch=3 if yv>=0 else 1
    else:
        assert yv!=0 and (yv>=0 or yv%3==0)
        ch=3 if yv>=2 else 7 if yv==1 else 5 if yv==-3 else 1
    admissible=({1,3} if plus else {3})
    return {n for n in (0,1) if (ch if n else 1) in admissible}

@cache
def group(q,t):
    E=Curve(q,-432*t*t)
    doubles=frozenset(E.add(Q,Q) for Q in E.points)
    evaluations={}
    for Q in E.points:
        if Q is None or Q[0]==0:evaluations[Q]=None
        else:
            x,y=Q;z=(y+36*t)*pow(6*x,-1,q)%q;w=(y-36*t)*pow(6*x,-1,q)%q
            evaluations[Q]=(z**6-w**6)%q
    return E,doubles,evaluations

def good(p,row):
    _,_,e,f,sg,cc,dd,c,d,t=row
    if t%p==0:return {0,1}
    c=norm(c,cc,p)%p;d=norm(d,dd,p)%p
    if not c or not d:return {0,1}
    a=allowed(p,c,d,t%p)
    if a is None:return {0,1}
    E,doubles,points=group(p,t%p)
    P=(12*t*pow(f-sg*e,-1,p)%p,36*t*(f+sg*e)*pow(f-sg*e,-1,p)%p)
    return {j for j in (0,1) if any(points[E.add(P if j else None,Q)] in a for Q in doubles)}

def run():
    eligible={tuple(r) for r in json.loads((ROOT/'whole-remaining.json').read_text())}
    results=[]
    for row in inputs():
        if tuple(row[:5]) not in eligible:continue
        active={0,1};proof=[]
        for p in [2,3]+[q for q in primes(179) if q>3]:
            new=wild(p,row) if p in (2,3) else good(p,row)
            if active&new!=active:
                proof.append([p,sorted(new)])
                active&=new
            if not active:break
        if not active:results.append([*row[:5],row[-1],nondivisor(row),proof])
    (ROOT/'parity.json').write_text(json.dumps(results,separators=(',',':'))+'\n')
    gaps=sorted({abs(r[5]) for r in results})
    (ROOT/'parity-gaps.gp').write_text('ts='+str(gaps)+';\n')
    print('complete seed subgroup exclusions',len(results),'abs(T) values',len(gaps),'nondivisible',sum(bool(r[6]) for r in results))
if __name__=='__main__':run()
