"""Construct seeds F=A+B with the independently specified slope x+y=z."""
from functools import lru_cache
from math import gcd
from pathlib import Path
import argparse, json, subprocess
from sympy import primerange
SMALL_PRIMES=tuple(primerange(5,401))
ROOT=Path(__file__).resolve().parent
def g(t):
    return 1+t**6+(1+t)**6
def val(n,p):
    e=0
    while not n%p:
        n//=p;e+=1
    return e,n
@lru_cache(maxsize=None)
def unitmask(p):
    sixth={pow(w,6,p) for w in range(1,p)}
    values={g(t)%p for t in range(p)}
    if any(g(t)%p==0 and (t**5+(1+t)**5)%p for t in range(p)):return set(range(1,p))
    return {v*w%p for v in values if v for w in sixth}
@lru_cache(maxsize=None)
def wild(p):
    mod=8 if p==2 else 9
    out=set()
    for t in range(mod*p):
        e,u=val(g(t),p)
        assert e<=1
        out.add((e,u%mod))
    return out
def viable(n):
    for p,q in [(2,8),(3,9)]:
        e,u=val(n,p)
        if (e%6,u%q) not in wild(p):return False
    for p in SMALL_PRIMES:
        e,u=val(n,p)
        if e%6:
            if not any(g(t)%p==0 and (t**5+(1+t)**5)%p for t in range(p)):return False
        elif u%p not in unitmask(p):return False
    return True
def enumerate_rows(gp,limit,cap):
    # Support of extra factors away from 2,3,7,11.
    primes=list(primerange(5,limit+1))
    src='g=1+x^6+(1+x)^6;\n'+f'forprime(p=5,{limit},if(p!=7&&p!=11&&#polrootsmod(g,p)==6,print(p)));\n'
    proc=subprocess.run([gp,'-fq'],input=src,text=True,capture_output=True,check=True)
    assert not proc.stderr,proc.stderr
    eligible={1};goodprimes=list(map(int,proc.stdout.split()))
    for p in goodprimes:
        for q in sorted(eligible):
            v=q*p
            while v<=limit:
                eligible.add(v);v*=p
    # Order the search by the right-hand side.
    rows=set()
    for a,b in [(1,42),(2,21),(3,14),(6,7)]:
        for u in eligible:
            for v in eligible:
                A=a**6*u;B=b**6*v
                if gcd(A,B)==1:rows.add(tuple(sorted([A,B])))
    candidates=[]
    for A,B in sorted(rows,key=lambda ab:sum(ab)):
        n=(A+B)**6-A**6-B**6
        if viable(n):
            candidates.append((A,B,n))
            if len(candidates)>=cap:break
    return candidates,len(rows)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--gp',default='gp');ap.add_argument('--limit',type=int,default=900);ap.add_argument('--cap',type=int,default=110)
    ap.add_argument("--out",default="candidates.jsonl")
    args=ap.parse_args();cs,total=enumerate_rows(args.gp,args.limit,args.cap)
    print('pair pool',total,'survivors tested up to cap',len(cs),flush=True)
    f='g=1+x^6+(1+x)^6;\n{one(i,n)=my(z=factor(n),r=List());for(j=1,matsize(z)[1],my(p=z[j,1],e=z[j,2]);if(p<=400||e%6==0,next);my(h=polrootsmod(g,p));if(!#h,print([i,0,p]);return());listput(r,[p,e,lift(h[1]) ]));print([i,1,Vec(r),Vec(z[,1]),Vec(z[,2])]);};\n'
    f+=''.join(f'one({i},{n});\n' for i,(_,_,n) in enumerate(cs))
    out=[];kept=[]
    proc=subprocess.Popen([args.gp,'-fq','-s','200M'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    proc.stdin.write(f);proc.stdin.close()
    with (ROOT/args.out).open('w',buffering=1) as fp:
        for row in proc.stdout:
            v=json.loads(row);i=v[0];A,B,n=cs[i]
            entry=[A,B,n,*v[1:]]
            fp.write(json.dumps(entry)+'\n');out.append(entry)
            if v[1]:kept.append(entry);print('ELS',A,B,flush=True)
    err=proc.stderr.read();assert proc.wait()==0 and not err,err
    assert len(out)==len(cs);print('everywhere-locally-soluble constructed seeds',len(kept))
if __name__=='__main__':main()
