"""Invert the first tangent via a rational right triangle and test two-sixth source completion."""
from pathlib import Path
import json,sys,subprocess,shutil
from math import gcd,prod
from collections import Counter
from fractions import Fraction
from functools import cache
from sympy import primerange
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT.parent/'r14-seven-compression'),str(ROOT.parent/'r13-free-pair')]
import classify,descend,descent
GP=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
def factors(vals):
    vals=sorted(set(vals));cmd=''.join(f'f=factorint({n});print([Vec(f[,1]~),Vec(f[,2]~)]);\n' for n in vals)
    result=subprocess.run([GP,'-fq','-s','128M'],input=cmd,text=True,capture_output=True,check=True);assert not result.stderr
    fs={n:dict(zip(*json.loads(l))) for n,l in zip(vals,result.stdout.splitlines())}
    assert all(prod(p**e for p,e in f.items())==n for n,f in fs.items())
    return fs
def candidate(m,n):
    a=2*m*n+m*m-n*n;b=2*m*n-m*m+n*n
    return Fraction(a*b,2*(m**4+n**4))
def run(cap):
    out=[];stats=Counter();kept=[];denoms=set()
    for m in range(2,cap+1):
        for n in range(1,m):
            if 2*m*n-m*m+n*n<=0 or gcd(n,m)!=1:continue
            stats['raw']+=1
            if (m|n)%2==0 or m%2!=n%2:stats['parity']+=1;continue
            # If one of m,n is divisible by 3 the unit value is 4 mod9.
            if (m*n)%3==0:stats['ternary']+=1;continue
            v=candidate(m,n);a,b=v.as_integer_ratio()
            # A/B becomes the integral sixth-class R=A B^5.
            R=a*b**5
            p=classify.partial(R)
            if p:stats['small-local']+=1;continue
            kept.append((m,n,a,b));denoms.update((a,b))
    fs=factors(denoms)
    prime_set={p for f in fs.values() for p in f}
    descent.certify_primes(GP,prime_set)
    for m,n,a,b in kept:
        f=fs[a].copy()
        for p,e in fs[b].items():f[p]=f.get(p,0)+5*e
        obs=next((p for p,e in f.items() if p%4==3 and e%6),0)
        if obs:stats['factor-local']+=1;continue
        ff=sorted((p,e%6) for p,e in f.items() if e%6)
        N=prod(p**e for p,e in ff)
        row=descend.go(N,ff);_,ga,sp,j=row
        if not any(z is None for u,v,z in ga):result='gauss'
        elif not any(z is None for u,v,z in sp):result='rational split'
        elif not any(any(z is None for u,v,z in G) and any(z is None for u,v,z in H) for A,B,G,H in j):result='joint'
        else:result='OPEN'
        out.append([m,n,a,b,N,ff,result,row]);stats[result]+=1
    print('max parameter',cap,'counts',dict(stats),'primes certified',len(prime_set),flush=True)
    print('remaining',[[m,n,a,b,N] for m,n,a,b,N,f,z,r in out if z=='OPEN'])
    (ROOT/f'tangent-{cap}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':run(int(sys.argv[1]))
