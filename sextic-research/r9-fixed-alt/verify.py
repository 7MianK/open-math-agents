from fractions import Fraction as F
from pathlib import Path
import json,math
HERE=Path(__file__).resolve().parent
seeds=[json.loads(r) for r in (HERE.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
def coordinates(a,b,c,z,n):
    C=32*n;q=a**6+32*b**6
    assert C*z**6==c**6+15*a*a*c**4+15*a**4*c*c+q
    for x,y,h2,h4,h6 in [(C*c*c,C*C*z**3,15*a*a*C,15*a**4*C*C,q*C**3),
            (q*C/c**2,q*C*C*z**3/c**3,15*a**4*C,15*a*a*q*C*C,q*q*C**3)]:
        assert y*y==x**3+h2*x*x+h4*x+h6
for u,v,w in [(1,2,1),(3,5,4),(2,3,6)]:
    n=u**6+v**6+w**6
    s=F(u+v,w);c=F(s.denominator*(u-v),w)
    coordinates(s.numerator,s.denominator,c,F(s.denominator,w),n)
for idx in (71,193):
    n,pr,ex=seeds[idx]
    q=132**6+32*103**6
    p,e=next((p,e) for p,e in zip(pr,ex) if e%6 and (32*q)%p)
    print('seed',idx,'finite c=0 and infinity fail at',p,'of valuation',e)
rows=[json.loads(r) for r in (HERE/'log.jsonl').read_text().splitlines()]
for i,j in [(71,0),(193,1)]:
    row=next(r for r in rows if r[:2]==[i,j])
    assert not row[3] and row[2][0]=='[1, [], []]' and json.loads(row[2][2])[:2]==[0,0]
print('Three planted triples passed both projections, including c=-1/2.')
