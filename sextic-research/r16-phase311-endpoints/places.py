"""Fixed endpoint local places for the two simultaneous equations."""
from functools import cache
from pathlib import Path
from math import gcd,prod
import sys,json
from sympy import primerange,factorint,sqrt_mod
ROOT=Path(__file__).resolve().parent
@cache
def table(p):
    ar=[-1]*p
    for a in range(p//2+1):ar[a*a%p]=a
    return ar

def rt(a,p):
    a%=p
    if p<10000:return table(p)[a]
    if not a:return 0
    if pow(a,(p-1)//2,p)!=1:return -1
    if p%4==3:return pow(a,(p+1)//4,p)
    return int(sqrt_mod(a,p))

def solve(p,f,c):
    S=f*f+c*c;K=c*c*(f**4+f*f*c*c+c**4)
    if c%p==0:
        return ['near-C']
    ss=S%p;kk=K%p
    if p%4==1 and ss and rt(ss,p)>=0:
        return ['infinity',rt(ss,p)]
    # Unit at infinity would force S to be a square modulo p. This is also
    # necessary at integral points when K=0 and S is a unit.
    if not kk and ss and rt(ss,p)<0:return ['impossible-norm']
    trial=min(p//2+1,3000)
    seen_singular=False
    for a in range(trial):
        x=(ss-a*a)%p
        if not x:continue
        m=(2*ss-x)%p
        dr=rt(m*m-4*kk*pow(x,-1,p),p)
        if dr<0:continue
        y=(m+dr)*((p+1)//2)%p;z=(m-y)%p
        b=rt(ss-y,p);e=rt(ss-z,p)
        if b<0 or e<0:continue
        abc=[a,b,e]
        if len({pow(t,4,p) for t in abc if t%p})>=2:
            assert (a*a+b*b+e*e-S)%p==0 and (a**6+b**6+e**6-f**6+2*c**6)%p==0
            return ['affine',a,b,e]
        seen_singular=True
    if not kk:
        # x ranges over all permutations above, so for any point with at
        # least one nonzero x, probing that permutation suffices.
        if not ss: return ['unresolved']
    if trial==p//2+1 and not seen_singular and (p%4==3 or ss and rt(ss,p)<0):return ['impossible']
    return ['unresolved']
def check(f,c):
    S=f*f+c*c;K=c*c*(f**4+f*f*c*c+c**4);M=2*S
    ps={2,3};facts=[]
    for z in (S,K,M**3-27*K,S**3-4*K):
        fs={int(p):int(e) for p,e in factorint(abs(z)).items()}
        assert prod(p**e for p,e in fs.items())==abs(z)
        facts.append(fs);ps.update(fs)
    rec={}
    for p in sorted(ps|set(map(int,primerange(2,2600)))):
        a=solve(p,f,c);rec[p]=a
        if a[0].startswith('impossible'):return dict(F=f,C=c,bad=p,reason=a)
    return dict(F=f,C=c,factors=facts,places=rec,open=[p for p,r in rec.items() if r[0]=='unresolved'])
if __name__=='__main__':
    limit=int(sys.argv[1]);stop=int(sys.argv[2])
    found=0
    for l in (ROOT/'candidates.txt').read_text().splitlines()[:limit]:
        f,c=map(int,l.split());out=check(f,c)
        print(json.dumps(out,separators=(',',':')),flush=True)
        if not out.get('bad') and not out['open']: found+=1
        if found>=stop:break
