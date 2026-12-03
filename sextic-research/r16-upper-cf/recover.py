"""Complete Gaussian norm enumeration, integral cube-coordinate tests, rational-pair descents."""
import argparse,json,sys
from collections import Counter
from functools import cache
from math import gcd,isqrt,prod
from pathlib import Path
from sympy import integer_nthroot,sqrt_mod

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'r15-segre-product'))
from free_second import classify


def mul(z,w):
    a,b=z;c,d=w
    return a*c-b*d,a*d+b*c


def power(z,k):
    w=(1,0)
    while k:
        if k&1:w=mul(w,z)
        z=mul(z,z);k//=2
    return w


@cache
def gaussian_prime(p):
    x=int(sqrt_mod(-1,p));assert x*x%p==p-1
    a,b=p,min(x,p-x)
    while b*b>p:a,b=b,a%b
    c=isqrt(p-b*b);assert b*b+c*c==p
    return b,c


def normal(z): return tuple(sorted(map(abs,z)))


def norm_pairs(fac):
    seed=(1,0);blocks=[]
    for p,e in fac:
        if p%4==3:
            if e%2:return set()
            seed=mul(seed,(p**(e//2),0))
        elif p==2:seed=mul(seed,power((1,1),e))
        else:
            x,y=gaussian_prime(p)
            blocks.append([mul(power((x,y),j),power((x,-y),e-j)) for j in range(e+1)])
    values=[seed]
    for block in blocks:values=[mul(z,b) for z in values for b in block]
    return {normal(z) for z in values}


def cube_pairs(n,fac):
    norm=norm_pairs(fac);sol=[]
    for x,y in norm:
        assert x*x+y*y==n
        if not x:continue
        a,ra=integer_nthroot(x,3);b,rb=integer_nthroot(y,3)
        if ra and rb:
            assert a**6+b**6==n;sol.append((a,b))
    return len(norm),sol


def controls():
    from sympy import factorint
    for n in [1,2,3,5,9,13,65,325,65*65,2*3**6,3**6+5**6,9**6+15**6]:
        fac=list(factorint(n).items());n=int(n)
        brute={(x,isqrt(n-x*x)) for x in range(isqrt(n//2)+1) if isqrt(n-x*x)**2==n-x*x}
        assert norm_pairs(fac)==brute
    for a,b in [(1,2),(3,5),(9,15),(6,6),(44,117)]:
        n=a**6+b**6;fact=list(factorint(n).items());assert (a,b) in cube_pairs(n,fact)[1]
    n=(44**6+117**6)//5**6;assert n*5**6==44**6+117**6
    fac=[(int(p),int(e)%6) for p,e in factorint(n).items() if e%6];assert classify(fac)[0]=='survives'
    print('12 exhaustive Gaussian norm controls, five positive integer pairs, and rational pair (44/5,117/5) passed',flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('source',type=Path);ap.add_argument('factors',type=Path);ap.add_argument('--live',type=Path,required=True);args=ap.parse_args()
    controls()
    rows=[list(map(int,l.split())) for l in args.source.read_text().splitlines()]
    ff=dict(json.loads(l) for l in args.factors.read_text().splitlines());assert {r[-1] for r in rows}==ff.keys()
    counts=Counter();smallest=None;one=[]
    with args.live.open('w',buffering=1) as out:
        for a,b,c,f,g,principal,n in rows:
            assert gcd(f,g)==gcd(a,gcd(b,c))==1 and (f**6-g**6*(a**6+b**6+c**6))==n>0
            fac=ff[n];assert prod(p**e for p,e in fac)==n;counts['rows']+=1
            if any(p%4==3 and e%6 for p,e in fac):counts['inert exclusion']+=1;continue
            counts['everywhere locally soluble']+=1
            representations,solutions=cube_pairs(n,fac);counts['Gaussian norm pairs']+=representations
            for x,y in solutions:
                xs=[g*a,g*b,g*c,x,y,f];assert min(xs)>0 and sum(t**6 for t in xs[:5])==f**6 and gcd(*xs)==1
                print('FOUND',*xs,flush=True);counts['integer witnesses']+=1
            reduced=[(p,e%6) for p,e in fac if e%6];N=prod(p**e for p,e in reduced)
            smallest=N if smallest is None else min(smallest,N)
            status,branches=classify(reduced);counts[status]+=1
            if status=='equal':
                h,ok=integer_nthroot(n//2,6);assert ok and 2*h**6==n;assert (h,h) in solutions
            if status in ('equal','survives'):
                payload={'F':f,'g':g,'shape':[a,b,c],'residual':n,'N':N,'factors':reduced,'branches':branches,'principal':principal}
                out.write(json.dumps(payload,separators=(',',':'))+'\n')
    print('row accounting',json.dumps(dict(counts),sort_keys=True),'smallest everywhere-local sixth-free class',smallest,flush=True)


if __name__=='__main__':main()
