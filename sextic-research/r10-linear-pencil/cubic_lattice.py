"""Complete rational t-height boxes on the unrestricted cubic quotient."""
import argparse
from functools import lru_cache
import json
from math import gcd, isqrt, prod
from pathlib import Path
import subprocess
from sympy import factorint, integer_nthroot
from progressions import HERE, load

def readrows(path):
    return [json.loads(row) for row in path.read_text().splitlines()]

def residues(gp, cases):
    program = ["{row(s,ps)=print(vector(#ps,j,lift(Vec(polrootsmod(x^3+15*s^2*x^2+15*s^4*x+s^6+32,ps[j])))))};"]
    program += [f'row({s},{list(pr)});' for _,s,pr in cases]
    r = subprocess.run([gp,'-fq','-s','128M'],input='\n'.join(program)+'\n',text=True,capture_output=True,check=True)
    assert not r.stderr, r.stderr
    out = [json.loads(row) for row in r.stdout.splitlines()]
    assert len(out)==len(cases)
    return out

def gauss(m,r):
    u,v=(m,0),(r,1)
    def norm(a): return a[0]*a[0]+a[1]*a[1]
    while True:
        if norm(u)>norm(v): u,v=v,u
        a,b=u;c,d=v;t=(2*(a*c+b*d)+norm(u))//(2*norm(u))
        if not t: return u,v
        v=c-t*a,d-t*b

def ceildiv(n,d): return -((-n)//d)

def vectors(m,r,H):
    (a,b),(c,d)=gauss(m,r)
    # Write (i,j)=q*(a,b)+v*(c,d). The determinant bounds v.
    vmax=(abs(a)+abs(b))*H//m
    for v in range(-vmax,vmax+1):
        if not v:
            for q in (-1,1):
                i,j=q*a,q*b
                if abs(i)<=H and 0<j<=H and gcd(i,j)==1: yield i,j
            continue
        lo,hi=None,None
        for t,e,L,U in [(a,c*v,-H,H),(b,d*v,1,H)]:
            if t<0:t,e,L,U=-t,-e,-U,-L
            if t:
                left,right=ceildiv(L-e,t),(U-e)//t
                lo=left if lo is None else max(lo,left)
                hi=right if hi is None else min(hi,right)
            elif not L<=e<=U:break
        else:
            for q in range(lo,hi+1):
                i,j=q*a+c*v,q*b+d*v
                if gcd(i,j)==1:yield i,j

def crt_rows(pr,rs):
    m,classes=1,[0]
    for p,rr in zip(pr,rs):
        inv=pow(m,-1,p)
        classes=[a+m*((r-a)*inv%p) for a in classes for r in rr]
        m*=p
    return m,classes

def evaluate(i,j,s):
    return ((i+15*s**2*j)*i+15*s**4*j*j)*i+(s**6+32)*j**3

def scan(idx,n,s,factors,rr,scale):
    C=prod(p**e for p,e in factors.items())
    h,ok=integer_nthroot(32*n//C,3)
    assert ok and C*h**3==32*n
    m,classes=crt_rows(factors,rr);H=scale*isqrt(m)
    checks=points=0;matches=[]
    mods=[(p,{C*k**3%p for k in range(p)}) for p in (7,13,19,31,37,43,61,67,73) if C%p]
    for r in classes:
        for i,j in vectors(m,r,H):
            checks+=1;f=evaluate(i,j,s)
            if f%C or any(f%p not in cubes for p,cubes in mods):continue
            k,ok=integer_nthroot(abs(f)//C,3)
            if ok:
                k*=1 if f>=0 else -1
                assert f==C*k**3
                from fractions import Fraction
                t,V=Fraction(i,j),Fraction(k,h*j)
                def square(x):
                    return x>=0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
                good=square(t) and square(V) and V>0 and t<s*s
                matches.append([i,j,int(k),good])
    return dict(i=idx,n=n,s=s,radical=m,H=H,classes=len(classes),tested=checks,matches=matches)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--gp',default='gp');ap.add_argument('--scale',type=int,default=5)
    args=ap.parse_args()
    rows=load();small=readrows(HERE/'small.jsonl')
    data=[(i,rows[i][0],s,dict(zip(rows[i][1],rows[i][2]))) for i,s,_ in small]
    for idx,(x,y,z) in enumerate([(1,5,3),(3,5,2),(11,13,6)]):
        n=x**6+y**6+z**6;s=(x+y)//z
        data.append((-idx-1,n,s,dict(factorint(n))))
    cases=[]
    for idx,n,s,pr in data:
        pr[2]=pr.get(2,0)+5
        cases.append((n,s,{int(p):int(e%3) for p,e in sorted(pr.items()) if e%3}))
    rr=residues(args.gp,cases); out=[]
    for (idx,*_),(n,s,pr),res in zip(data,cases,rr):
        out.append(scan(idx,n,s,pr,res,args.scale))
    actual=[r for r in out if r['i']>=0]; controls=out[len(actual):]
    assert all(any(hit[-1] for hit in row['matches']) for row in controls),controls
    (HERE/'cubic-boxes.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in out))
    for group in (actual,controls):
        print(len(group),'rows,',sum(r['classes'] for r in group),'classes,',sum(r['tested'] for r in group),'primitive vectors,',
              sum(len(r['matches']) for r in group),'affine cubic points')
        print('min/max height:',min(r['H'] for r in group),max(r['H'] for r in group))
        print('first hits:',[(r['i'],r['matches'][:3]) for r in group if r['matches']][:10])
if __name__=='__main__': main()
