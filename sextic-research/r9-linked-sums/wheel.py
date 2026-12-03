"""Enumerate the height-bounded two-dimensional congruence lattices by residue windows."""
import argparse,json,time
from fractions import Fraction
from pathlib import Path
from math import gcd
from sympy import integer_nthroot
from height import S,D,f,fs,data,crt_roots,reduced,intersect
ROOT=Path(__file__).resolve().parent
MODS=(64,81,49,13,19,31,43,61,73,79,97,109,127,151,157,163)

def windows(m,x,y,t,w,X,Y,width):
    pw=[pow(j,6,m) for j in range(m)]
    allowed={X*p%m for p in pw}
    rep=((1<<(m*((width+2*m-1)//m)))-1)//((1<<m)-1)
    x%=m;y%=m;t%=m;w%=m;Y%=m
    if m not in (64,81,49):
        # At a nonzero second coefficient k divide by its sixth power.
        good0=((pw[x]-Y*pw[y])%m in allowed and gcd(x,y,m)==1)
        offsets=[j for j in range(m) if (pw[(x*j+t)%m]-Y*pw[(y*j+w)%m])%m in allowed and gcd(x*j+t,y*j+w,m)==1]
        zbits=sum(1<<j for j in range(1,m)) if good0 else 0
        return [zbits*rep]+[sum(1<<(j*k%m) for j in offsets)*rep for k in range(1,m)]
    ans=[]
    for k in range(m):
        bits=0
        for j in range(m):
            a=(x*j+t*k)%m;b=(y*j+w*k)%m
            if gcd(a,b,m)==1 and (pw[a]-Y*pw[b])%m in allowed:bits|=1<<j
        ans.append(bits*rep)
    return ans

def scan(B,S,D,f,roots,mods=MODS,checked=None):
    W=int(integer_nthroot(D,6)[0]);counts=[0,0,0];hits=[]
    for c in roots:
        (x,y),(t,w)=reduced(c,S,W);det=S*W;maxk=(abs(x)+abs(y))*B//det
        assert y%W==0 and w%W==0
        maxwidth=1+B//max(abs(x),abs(y));si=[windows(m,x,y//W,t,w//W,S,D,maxwidth) for m in mods]
        for k in range(-maxk,maxk+1):
            a,b=intersect(x,k*t,1,B);aa,bb=intersect(y,k*w,W,B);lo=max(a,aa);hi=min(b,bb)
            if lo>hi:continue
            width=hi-lo+1;counts[0]+=width;assert width<=maxwidth
            bits=(1<<width)-1
            for m,rows in zip(mods,si):
                bits &= rows[k%m]>>(lo%m)
                if not bits:break
            while bits:
                low=bits&-bits;bits^=low;j=lo+low.bit_length()-1
                z=j*x+k*t;v=(j*y+k*w)//W;counts[1]+=1
                if gcd(z,v)>1 or gcd(v,S)>1:continue
                n,r=divmod(z**6-D*v**6,S);assert r==0
                if n<=0:continue
                u,ok=integer_nthroot(n,6);counts[2]+=1
                if checked is not None:checked.append([z,v,int(u)])
                if ok and gcd(int(u),v,z)==1:hits.append([z,int(u),v])
    return counts,hits

def main(B):
    W,rs=data();start=time.monotonic();checked=[];counts,hits=scan(B,S,D,f,rs,checked=checked)
    out={'height':B,'weighted_base':W,'residue_classes':len(rs),'pairs_in_boxes':counts[0],'pass_all_windows':counts[1],'exact_roots_tested':counts[2],'exact_checks_Z_V_floorU':checked,'hits':hits,'seconds':round(time.monotonic()-start,3)}
    (ROOT/f'wheel-{B}.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('bounds',nargs='+',type=int);a=p.parse_args()
    for B in a.bounds:main(B)
