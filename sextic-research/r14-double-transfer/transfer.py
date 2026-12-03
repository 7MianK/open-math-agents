"""Transfer positive three-versus-three identities to pointed diagonal cubics."""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path
import csv,json,re,sys
from sympy import primerange
ROOT=Path(__file__).resolve().parent
def readcat():
    src=[]
    for row in csv.DictReader((ROOT/'three-sums.csv').open()):
        ss=[]
        for side in row['Identity'].split('='):
            terms=[]
            for term in side.split('+'):
                m=re.fullmatch(r'\s*(?:(\d+)[·*])?(\d+)\^6\s*',term)
                assert m,term
                terms.extend([int(m[2])]*int(m[1] or '1'))
            assert len(terms)==3;ss.append(sorted(terms))
        a,b=ss;assert sum(x**6 for x in a)==sum(x**6 for x in b) and not set(a)&set(b)
        src.append(ss)
    return src
def seeds(src):
    jobs={}
    for j,row in enumerate(src):
        for side in (0,1):
            ab=row[side];g=gcd(*ab);xs=[x//g for x in ab]
            for h in range(3):
                c=xs[h];a,b=xs[:h]+xs[h+1:]
                jobs.setdefault((a,b,c),[j,side])
    return jobs
def local(K,L,p,e):
    q=p**e
    unit={pow(j,6,q) for j in range(1,q) if j%p}
    nonunit={pow(j,6,q) for j in range(0,q,p)}
    allp=nonunit|unit
    for a,b,c in ((unit,allp,allp),(nonunit,unit,allp),(nonunit,nonunit,unit)):
        if any((K*x+L*y)%q in c for x in a for y in b):return True
    return False
def norm(v,p=0):
    if p:
        v=[i%p for i in v];w=next(i for i in v if i)
        return tuple(i*pow(w,-1,p)%p for i in v)
    g=gcd(*v);assert g
    if next(i for i in reversed(v) if i)<0:g=-g
    return tuple(i//g for i in v)
def sec(P,Q,cf,p=0):
    if P!=Q:
        h=sum(c*x*x*y for c,x,y in zip(cf,P,Q))
        t=sum(c*x*y*y for c,x,y in zip(cf,P,Q))
        return norm([t*x-h*y for x,y in zip(P,Q)],p)
    aa=[c*x*x for c,x in zip(cf,P)]
    k=next(i for i in range(3) if P[i] and any(aa[j]%(p or (abs(aa[j])+1)) for j in range(3) if j!=i))
    i,j=(k+1)%3,(k+2)%3;v=[0]*3;v[i],v[j]=aa[j],-aa[i]
    f=sum(c*y**3 for c,y in zip(cf,v));d=sum(c*x*y*y for c,x,y in zip(cf,P,v))
    return norm([f*x-3*d*y for x,y in zip(P,v)],p)
def iterate(start,cf,p=0):
    q0=norm(start,p);q1=sec(q0,q0,cf,p);q=q0
    while True:
        yield q
        q=sec(q0,sec(q1,q,cf,p),cf,p)
        if p and q==q0:return
def allowed(P,p):
    x=next(v for v in P if v)
    return all(not y or pow((y*x)%p,(p-1)//2,p)==1 for y in P)
def actual(P):
    x,y,z=P
    if min(P)<=0:return False
    return all(isqrt(w)**2==w for w in [x,y,z]) # primitive projective square triple
def run():
    catalogue=readcat();jobs=seeds(catalogue)
    outputs=[];summary=Counter()
    primes=[int(p) for p in primerange(5,300)]
    for (a,b,c),source in jobs.items():
        L=a**6+b**6;K=L+c**6;r=dict(abc=[a,b,c],source=source,K=K,L=L)
        tests=[(2,3),(3,2),(7,1)]+[(p,1) for p in primes if p!=7]
        obs=next(([p,e] for p,e in tests if not local(K,L,p,e)),None)
        if obs:r['local']=obs;summary['local']+=1
        else:
            logs=[];period=1;live={0}
            # Intersect admissible residues for the integral multiple of the line divisor.
            for p in primes:
                if K*L%p==0:continue
                orbit=list(iterate((1,-1,c*c),(K,L,-1),p));m=len(orbit)
                inds={j for j,Q in enumerate(orbit) if allowed(Q,p)}
                if len(inds)==m:continue
                from math import lcm
                M=lcm(period,m);g=gcd(period,m)
                if M>300000 or (len(live)*len(inds)>300000):continue
                new={k for k in range(M) if k%period in live and k%m in inds}
                logs.append([p,m,sorted(inds),len(new)])
                live=new;period=M
                if not live:break
            r['orbit']=logs;r['modulus']=period;r['allowed_count']=len(live)
            if live:
                signed=sorted(set(j for j in range(-32,33) if j%period in live));r['short_possible']=signed
                summary['live']+=1
            else:summary['orbit']+=1
        outputs.append(r)
    (ROOT/'certificate.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for r in outputs))
    print('catalogue',len(catalogue),'curves',len(outputs),'summary',dict(summary))
    print('pointed curve survivors',[(r['abc'],r['short_possible']) for r in outputs if r.get('allowed_count')][:20])
if __name__=='__main__':run()
