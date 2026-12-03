from math import gcd,lcm
from itertools import product
from collections import Counter
import json
from pathlib import Path
from fibres import ROOT,powers,primes

MODELS = {
 196: (-621479580886602828, (4462237,9393008885)),
 510: (-17649065337484105861803,(26846643,41236443648))
}

class Curve:
    def __init__(self,q,b):
        self.q=q; self.b=b%q
        roots={}
        for y in range(q): roots.setdefault(y*y%q,[]).append(y)
        self.points=[None]+[(x,y) for x in range(q) for y in roots.get((x**3+b)%q,())]
    def add(self,a,b):
        if a is None:return b
        if b is None:return a
        q=self.q;x1,y1=a;x2,y2=b
        if x1==x2 and (y1+y2)%q==0:return None
        m=(3*x1*x1*pow(2*y1,-1,q) if a==b else (y2-y1)*pow(x2-x1,-1,q))%q
        x=(m*m-x1-x2)%q
        return x,(m*(x1-x)-y1)%q
    def mul(self,n,a):
        r=None
        while n:
            if n%2:r=self.add(r,a)
            a=self.add(a,a);n//=2
        return r
    def local(self,P,c,d,t,scale):
        q=self.q
        if P is None or P[0]==0:
            return 2*t*pow(d,-1,q)%q in powers(q,3)
        x,y=P;x=x*scale**2%q;y=y*scale**3%q
        w=(y-36*t)*pow(6*x,-1,q)%q
        z=(y+36*t)*pow(6*x,-1,q)%q
        assert (z**3-w**3-t)%q==0
        return ((z**6-w**6-c)*pow(d,-1,q))%q in powers(q,6)
    def residue(self,m,P,allowed):
        q=self.q
        images={self.mul(m,a) for a in self.points}
        good={self.add(a,b) for a in allowed for b in images}
        vals=[];a=None
        while not vals or a not in images:
            vals.append(a in good)
            a=self.add(a,P)
        return len(vals),tuple(j for j,ok in enumerate(vals) if ok)
def scan(row,m,bound=350):
    idx=row[0];c,d,t=row[-3:];b,P=MODELS[idx]
    from sympy import integer_nthroot, factorint
    scale,ok=integer_nthroot((-432*t*t)//b,6);assert ok and -432*t*t==b*scale**6
    need=set(factorint(m)); evidence={}
    active=set(range(m));log=[]
    for q in primes(bound):
        if (6*t*d)%q==0:continue
        E=Curve(q,b); pt=tuple(a%q for a in P)
        for ell in list(need):
            if len(E.points)%ell==0 and all(E.mul(ell,a)!=pt for a in E.points):
                evidence[ell]=q;need.remove(ell)
        if active:
            marked=[a for a in E.points if E.local(a,c,d,t,scale)]
            if gcd(m,len(E.points))>1:
                o,r=E.residue(m,pt,marked)
                assert m%o==0
                to_keep=set(r)
                nxt={v for v in active if v%o in to_keep}
                if len(nxt)<len(active):
                    log.append((q,o,list(r),len(nxt)));active=nxt
        if not active and not need:break
    print(idx,'m',m,'unproven index primes',need,'nondiv',evidence,'survivors',len(active),'cuts',[(q,o,len(r),n) for q,o,r,n in log],flush=True)
    return dict(m=m, index_prime_witnesses=evidence, missing=list(need), survivors=sorted(active),cuts=log)
if __name__=='__main__':
    rows=json.loads((ROOT/'open-bad.json').read_text())
    for row in rows:
        if row[0] not in MODELS:continue
        idx=row[0];ans=scan(row,2**4*3**3*5*7*11*13,500)
        (ROOT/f'mw-{idx}.json').write_text(json.dumps(ans,separators=(',',':'))+'\n')
