"""Exact primitive joint local tests by the sets of cubes and sixth powers in Q_p."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from math import gcd
import json

HERE=Path(__file__).resolve().parent
N=131944506981915861938433
assert N%64==1 and N%9==3 and N%7==1

def order(r,p):
    r=F(r);assert r
    x=abs(r.numerator);y=r.denominator;k=0
    while x%p==0:x//=p;k+=1
    while y%p==0:y//=p;k-=1
    return k

def residue(r,m):
    r=F(r);return r.numerator*pow(r.denominator,-1,m)%m

def power(r,e,p):
    if not r:return False  # Seek nonzero roots only; selected charts give nonzero representatives.
    k=order(r,p)
    if k%e:return False
    u=r/F(p)**k
    if (p,e)==(2,3):return True
    if (p,e)==(2,6):return residue(u,8)==1
    if (p,e)==(3,3):return residue(u,9) in (1,8)
    if (p,e)==(3,6):return residue(u,9)==1
    if (p,e)==(7,3):return residue(u,7) in (1,6)
    if (p,e)==(7,6):return residue(u,7)==1
    raise ValueError

def check(a,b,p,chart,c):
    t=F(a,b)
    if chart=='z=1':x=c**3;y=t-x;z=F(1);other=y
    else:x=F(1);y=c**3;z=(x+y)/t;other=z
    w=(x*x+y*y+z*z)/N
    assert b*(x+y)==a*z and N*w==x*x+y*y+z*z
    if not (power(other,3,p) and power(w,6,p)):return None
    return dict(chart=chart,fixed=c,cube=str(other),sixth=str(w))

def solve(a,b,p):
    assert a>0 and b>0 and gcd(a,b)==1;t=F(a,b);k=order(t,p)
    if p==3:
        if k<0:return 'nonintegral slope'
        for c in [1,2,4,5,7,8]:
            ans=check(a,b,p,'z=1',c)
            if ans:return ans
        return 'no unit pair modulo 27'
    if k>=3:
        scaled=t/p**3
        for c in range(1,p+1):
            possible=scaled-c**3
            if possible and order(possible,p)==0 and power(possible,3,p):
                ans=check(a,b,p,'z=1',p*c);assert ans;return ans
        return 'scaled sum of two cubes impossible modulo 7'
    if k<0 and k%3==0 and (p==2 or residue(F(1,t)/F(p)**(-k),7) in (1,6)):
        ans=check(a,b,p,'x=1',p);assert ans;return ans
    return 'valuation or unit of slope excludes both primitive charts'

def main():
    src=HERE.parent/'r9-slope-map/first-1m.jsonl';rows=sorted((max(a,b),a,b) for a,b,r in map(json.loads,src.read_text().splitlines()) if r is None)
    full=[]
    for h,a,b in rows:
        tests={p:solve(a,b,p) for p in (2,3,7)};full.append(dict(height=h,a=a,b=b,local=tests))
    def good(row,ps):return all(isinstance(row['local'][p],dict) for p in ps)
    summ={}
    for ps in [(2,),(3,),(7,),(2,3),(2,3,7)]:
        sel=[r for r in full if good(r,ps)];summ[str(ps)]=[len(sel),[(r['a'],r['b']) for r in sel[:4]]]
    print(json.dumps(summ,indent=2));(HERE/'certificates.jsonl').write_text(''.join(json.dumps(x,separators=(',',':'))+'\n' for x in full))
if __name__=='__main__':main()
