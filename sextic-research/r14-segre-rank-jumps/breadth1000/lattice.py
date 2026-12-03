"""Search another rational point of the diagonal cubic via its full root lattices."""
import json,sys,subprocess
from math import gcd,isqrt
from seeds import ROOT,GP
def intervals(M,r,Z):
    a,b,c,e=M,0,r,1
    while True:
        h=a*a+b*b;hh=c*c+e*e
        if hh<h:a,b,c,e,h=c,e,a,b,hh
        k=a*c+b*e
        if 2*abs(k)<=h:break
        n=(2*k+h)//(2*h);c,e=c-n*a,e-n*b
    if a*e-b*c<0:c,e=-c,-e
    assert a*e-b*c==M
    bounds=[a*v-b*u for u in (-Z,Z) for v in (1,Z)]
    for j in range(-(-min(bounds)//M),max(bounds)//M+1):
        low,high=-10**100,10**100
        for m,k in ((a,-Z-c*j),(-a,c*j-Z),(b,1-e*j),(-b,e*j-Z)):
            if m>0: low=max(low,-(-k//m))
            elif m<0:high=min(high,k//m)
            elif k>0:low,high=1,0;break
        if j==0:
            for k in (-1,1):
                if low<=k<=high:yield a*k,b*k,0,0,1
        elif low<=high:
            yield a*low+c*j,b*low+e*j,a if high>low else 0,b if high>low else 0,high-low+1
def run(mult,limit):
    data=json.loads((ROOT/'screened.json').read_text())[:limit]
    cmd='''{get(s,t)=my(f=factor(s),g=factor(t),hs=1,ht=1);for(i=1,matsize(f)[1],hs*=f[i,1]^(f[i,2]\\3));for(i=1,matsize(g)[1],ht*=g[i,1]^(g[i,2]\\3));my(a=s/hs^3,b=t/ht^3,rr=List());for(i=1,matsize(g)[1],my(p=g[i,1],e=g[i,2]%3);if(!e||3*a%p==0,next);listput(rr,[p,e,Vec(lift(polrootsmod(x^3+a,p)))]));[a,b,hs,ht,Vec(rr)];}\n'''
    p=subprocess.run([GP,'-fq'],input=cmd+''.join(f'print(get({r[4]},{r[5]}));\n' for r in data),capture_output=True,text=True,check=True)
    assert not p.stderr
    entries=[]
    for i,(row,line) in enumerate(zip(data,p.stdout.splitlines(),strict=True)):
        a,b,s,t,parts=json.loads(line);M=1;roots=[0]
        for prime,e,rs in parts:
            m=prime**e
            if e==2:rs=[x+prime*(-((x**3+a)//prime)*pow(3*x*x,-1,prime)%prime) for x in rs]
            assert all((x**3+a)%m==0 for x in rs) and rs
            roots=[x+M*((y-x)*pow(M,-1,m)%m) for x in roots for y in rs];M*=m
        z=min(isqrt(M)*mult,10**13)
        print('N',i,a,b)
        entries.append([row,a,b,s,t,M,z,len(roots)])
        for r in roots:
            for p in intervals(M,r,z):print('L',*p)
    (ROOT/'lattice-targets.json').write_text(json.dumps(entries,separators=(',',':'))+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
