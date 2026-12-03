"""Every coprime positive AP of midpoint at most the command-line limit."""
from pathlib import Path
from functools import reduce
import sys, json
from math import gcd
from sympy import factorint
from locus import visit

def makeforms(z,d):
    bs=(z-d,z,z+d);k=next(i for i,b in enumerate(bs)if gcd(b,21)==1)
    order=[(k+i)%3 for i in range(3)]
    b=[bs[i] for i in order];P=[a*a for a in b];D=[(-P[1]**2,-P[2]**2),(P[0]**2,0),(0,P[0]**2)]
    v=[sum(w[i] for w in [(a**3,3*a*a*b,3*a*b*b,b**3) for a,b in D]) for i in range(4)]
    ss=[sum(t[i] for t in [(p*a*a,2*p*a*b,p*b*b)for p,(a,b) in zip(P,D)]) for i in range(3)]
    g=[]
    for p,(a,b) in zip(P,D):
        term=[a*ss[0],a*ss[1]+b*ss[0],a*ss[2]+b*ss[1],b*ss[2]]
        g.append(tuple(p*u-3*w for u,w in zip(v,term)))
    g.append(tuple(v));den=reduce(gcd,[u for row in g for u in row])
    return bs,order,[tuple(u//den for u in row) for row in g]

def tangent(p,bs,idx):
    P=[b*b%p for b in bs];V=[v**3%p for v in P]
    R=[P[i]*(V[(i+1)%3]-V[(i+2)%3])%p for i in range(3)]
    if not any(R):return True
    for r in [P,R]:
        chi={pow(x if i==idx else -x,(p-1)//2,p) for i,x in enumerate(r)if x}
        if len(chi)<=1:return True
    return False
if __name__=='__main__':
    H=int(sys.argv[1]) if len(sys.argv)>1 else 100
    lo=int(sys.argv[2]) if len(sys.argv)>2 else 2
    for z in range(lo,H+1):
        for d in range(1,z):
            if gcd(z,d)!=1:continue
            bs,order,gs=makeforms(z,d)
            excluded=["real",None,None]
            for pos in (1,2):
                gg=[tuple(v*(1 if i==3 or order[i]==pos else -1) for v in r)for i,r in enumerate(gs)]
                for p in [3,7,2,5,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103]:
                    x,n,c=visit(gg,p,40000)
                    if x is None:
                        excluded[pos]=[p,n,c];break
                if excluded[pos] is None:
                    for p,e in factorint(sum(b**6 for b in bs)).items():
                        if p>3 and e%6 and not tangent(p,bs,pos):
                            excluded[pos]=['tangent',p];break
            print(json.dumps([z,d,excluded],separators=(',',':')),flush=True)
