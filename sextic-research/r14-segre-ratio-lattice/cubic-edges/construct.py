"""Take independent points on the plus cubic and screen the unrestricted second sixth-power edge."""
from pathlib import Path
from math import gcd
from fractions import Fraction as Q
from functools import cache
from itertools import product
from sympy import primerange,integer_nthroot
import json,sys,subprocess,importlib.util
ROOT=Path(__file__).resolve().parent
old=ROOT.parent.parent/'r14-segre-rank-jumps';sys.path.insert(0,str(old))
from seeds import GP
from group_sieve import plus,powers,reduce
spec=importlib.util.spec_from_file_location('rj_recover',old/'recover.py');rr=importlib.util.module_from_spec(spec);spec.loader.exec_module(rr)
def cert(k,P,Q):
    b=-432*k*k
    if integer_nthroot(-b,3)[1]:return None
    used=set();rows=[]
    for p in primerange(5,400):
        if k%p==0 or any(g.denominator%p==0 for pt in (P,Q) for g in pt):continue
        for u in range(p):
            if (u**3+b)%p:continue
            bits=tuple(int(pow((x.numerator*pow(x.denominator,-1,p)-u)%p or 3*u*u,(p-1)//2,p)!=1) for x,y in (P,Q))
            if any(bits) and bits not in used:used.add(bits);rows.append([int(p),u,bits])
            if len(rows)==2:return rows
    return None
def sieve(row,P,R,H):
    k,a,b,c=row;opts=[(i,j,sg) for i in range(-H,H+1) for j in range(1,H+1) for sg in [-1,1]]
    trace=[]
    for p in [7,19,31,43,67,79,139,223]:
        if (c*k)%p==0:continue
        pp,rp=[reduce(rr.vec(Z),p) for Z in [P,R]]
        arr=powers(pp,2*H+1,p); neg=None if arr[H] is None else (arr[H][0],-arr[H][1]%p)
        arr=[plus(z,neg,p) for z in arr];rs=powers(rp,H+1,p)
        sixth={pow(j,6,p) for j in range(p)};ok={(x+y)%p for x in sixth for y in sixth}
        @cache
        def check(z,sg):
            if z is None or z[0]==0:return True
            x,y=z;h=pow(c,3,p)*y*(y*y+3888*k*k)*pow(108*x**3,-1,p)%p
            return sg*h%p in ok
        opts=[(i,j,s) for i,j,s in opts if check(plus(arr[i+H],rs[j],p),s)]
        trace.append([p,len(opts)])
    # Compute only surviving directions at 2,3,7; arithmetic with 130 digits of p-adic precision.
    def v(pt):return '['+','.join(f'{y}+O(pr^130)' for y in pt)+']'
    def pv(z):return '['+','.join(map(str,z))+']'
    for p in [2,3,7]:
        cmd=f'''pr={p};E=ellinit([0,{-432*k*k}]+vector(2,i,O(pr^130)));P={v(P)};Q={v(R)};K={k};C={c};
u3(h)=my(t=valuation(h,pr),u=lift(h/pr^t)); if(pr==2,(t%6==0 && u%8==1)||(t%6==1&&u%4==1), t%6==0 && (if(pr==3,u%9==1||u%9==2,u%7==1||u%7==2)));
pp=vector({2*H+1},i,ellmul(E,P,i-{H+1}));qq=vector({H},i,ellmul(E,Q,i));
'''
        def chunk(cs):
            return 'v0=['+','.join(pv(x) for x in cs)+'];for(hh=1,#v0,vv=v0[hh];Z=elladd(E,pp[vv[1]+'+str(H+1)+'],qq[vv[2]]);if(#Z==1,next);x=Z[1];y=Z[2];if(!x||!y,print(vv);next);h=vv[3]*C^3*y*(y^2+3888*K^2)/(108*x^3);if(!h||padicprec(h,pr)-valuation(h,pr)<4||u3(h),print(vv)));\n'
        cmd+=''.join(chunk(opts[g:g+200]) for g in range(0,len(opts),200))
        z=subprocess.run([GP,'-fq','-s','100M'],input=cmd,text=True,capture_output=True,check=True)
        assert not z.stderr,z.stderr
        opts=[json.loads(s) for s in z.stdout.splitlines()]
        trace.append([str(p)+'-adic',len(opts)])
    return trace,opts
def verify(row,P,R,opts):
    k,a,b,c=row;out=[]
    for i,j,sg in opts:
        x,y=rr.add(rr.mul(i,P),rr.mul(j,R))
        if abs(y)>=36*k or (y>0)!=(sg>0):continue
        f,e=sorted((Q(c*(36*k+y),6*x),Q(c*(36*k-y),6*x)),reverse=True)
        assert f>e>0 and f**3+e**3==a**6+b**6
        h=f**3-e**3
        # Verify every wild-symbol filter with exact rational arithmetic.
        for p,m in [(2,8),(3,9),(7,7)]:
            n,d=h.as_integer_ratio();z=0
            while n%p==0:n//=p;z+=1
            while d%p==0:d//=p;z-=1
            u=n*pow(d,-1,m)%m
            assert (z%6==0 and u in ((1,) if p==2 else (1,2))) or (p==2 and z%6==1 and u%4==1)
        out.append(dict(i=i,j=j,digits=len(str(f.numerator)),F=rr.vec((f,e)),alpha=[h.numerator,h.denominator]))
    return out
def main(H):
    out=[];inp=[json.loads(l) for l in (ROOT/'ranks.jsonl').read_text().splitlines()]
    for row,pts in inp:
        if not pts:continue
        k,a,b,c=row;X,Y=Q(a*a,c),Q(b*b,c);P=(12*k/(X+Y),36*k*(X-Y)/(X+Y))
        assert P[1]**2==P[0]**3-432*k*k
        candidates=[(Q(n,d),Q(h,g)) for n,d,h,g in pts]
        extra=next(((R,z) for R in candidates if (z:=cert(k,P,R))),None)
        if not extra:continue
        R,z=extra;assert R[1]**2==R[0]**3-432*k*k
        trace,opts=sieve(row,P,R,H);lifts=verify(row,P,R,opts)
        out.append(dict(row=row,P=rr.vec(P),Q=rr.vec(R),independence=z,trace=trace,lifts=lifts))
        print(row,len(opts),len(lifts),flush=True)
        (ROOT/'construct.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
    sys.set_int_max_str_digits(0);main(int(sys.argv[1]))
