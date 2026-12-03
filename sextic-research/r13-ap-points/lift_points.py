"""Recover positive arithmetic progressions from elliptic rational points and their sums."""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from itertools import combinations
from math import isqrt,gcd
from field_data import ROOT, gp
import json
def main():
    rows=json.loads((ROOT/'fields.json').read_text())['rows'];groups=defaultdict(set)
    # Direct x=a/b, sqrt(b*C/k)=u. sqrt(P/N)=u/(sqrt(N/k)*b^2).
    for l in (ROOT/'points.txt').read_text().splitlines():
        i,m,a,b,u=map(int,l.split());n,k,fab=rows[i];s=isqrt(n//k);assert k*s*s==n
        groups[i,m].add((F(m*n*a,b),F(m*n*n*u,b*b*s)))
    # The cover search uses E_k; its points map to E_N by (X,Y)->(s² X,s³ Y).
    for path in [ROOT/'covers.jsonl',*sorted(ROOT.glob('deep-*.jsonl'))]:
        for l in path.read_text().splitlines():
            i,k,m,h,result,*_=json.loads(l)
            if not isinstance(result,list):continue
            n=rows[i][0];s=isqrt(n//k)
            for a,b,c,d in result[4]:groups[i,m].add((s*s*F(a,b),s*s*s*F(c,d)))
    for path in sorted(ROOT.glob('conic-*.jsonl')):
        for l in path.read_text().splitlines():
            i,n,m,label,h,res,*_=json.loads(l)
            if isinstance(res,list):
                for a,b,c,d in res[1]:groups[i,m].add((F(a,b),F(c,d)))
    prog=r'''
{trylift(n,m,P)=if(#P<2||P[1]<=0,return([]));my(r,w);
if(!issquare(P[1]/(m*n),&r)||r==0,return([]));
if((m==2 && r>=1)||(m==3 && r<=1),return([]));
if(!ispower(abs(P[2])/(m*n^2),3,&w),return([]));if(m==3,r=1/r);
[numerator(r),denominator(r),numerator(w),denominator(w)];}
{search(n,m,pts)=my(E=ellinit([0,30*n,0,30*m*n^2,6*m*n^3]),wins=List(),ct=0);
for(i=1,#pts,if(!ellisoncurve(E,pts[i]),error("off quotient"));
 for(a=1,8,ct++;my(V=trylift(n,m,ellmul(E,pts[i],a)));if(#V,listput(wins,V))));
 for(i=1,#pts,for(j=i+1,#pts,for(a=1,3,for(b=-3,3,if(b,ct++;my(V=trylift(n,m,elladd(E,ellmul(E,pts[i],a),ellmul(E,pts[j],b))));if(#V,listput(wins,V)))))));
 print([ct,Vec(Set(Vec(wins)))]);}
'''
    jobs=sorted(groups)
    for i,m in jobs:
        n=rows[i][0];v='['+','.join(f'[{a},{b}]' for a,b in sorted(groups[i,m]))+']'
        prog+=f'search({n},{m},{v});\n'
    out=[]
    for (i,m),(ct,wins) in zip(jobs,gp(prog)):
        n,k,fab=rows[i];f=[]
        for d,z,a,b in wins:
            t=F(a,b)*(z if m==2 else d)
            assert 0<d<z and gcd(d,z)==1 and (z-d)**6+z**6+(z+d)**6==n*t**6
            f.append([d,z,t.numerator,t.denominator])
            if fab:
                F0,A,B=fab
                from sympy import integer_nthroot
                c,ok=integer_nthroot((F0**6-A**6-B**6)//(21**6*n),6);assert ok
                lam=F(21*c,t)
                assert F0**6==A**6+B**6+lam**6*((z-d)**6+z**6+(z+d)**6)
        out.append(dict(index=i,N=n,curve=m,points=len(groups[i,m]),combos=ct,lifts=f))
    (ROOT/'lifts.json').write_text(json.dumps(out,indent=2)+'\n')
    print('explicit target points',sum(x['points'] for x in out if x['index']<3821),'control points',sum(x['points'] for x in out if x['index']>=3821),'group expressions',sum(x['combos'] for x in out),'control lifts',[(x['index'],x['curve'],x['lifts']) for x in out if x['lifts']])
if __name__=='__main__':main()
