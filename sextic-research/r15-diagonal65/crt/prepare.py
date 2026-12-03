"""Prime-power roots, CRT classes, and exact reduced lattices for diagonal sextics."""
import argparse,json,math,subprocess
from collections import defaultdict
from itertools import product
from pathlib import Path
from sympy import integer_nthroot

ROOT=Path(__file__).resolve().parent
PRIORITY={299,1739,1829,2215,2593,2693,2761,2851}
CONTROLS=[(67,562,11),(3165,107,11),(2964,1579,11),(2897,2141,11)]


def gp_roots(gp,primes):
    ps=sorted(set(primes)-{2,3,5,13})
    script='one(p)={my(x=sqrtn(Mod(-65,p),6,&w),d=gcd(6,p-1));print([p,vecsort(vector(d,j,lift(x*w^(j-1))))]);};\n'
    r=subprocess.run([gp,'-fq'],input=script+''.join(f'one({p});\n' for p in ps),text=True,capture_output=True,check=True)
    assert not r.stderr,r.stderr
    answer=dict(json.loads(s) for s in r.stdout.splitlines());assert set(answer)==set(ps)
    return answer


def local(p,e,rootmap):
    if p in (2,3,5,13):
        roots=[v for v in range(p) if (v**6+65)%p==0]
    else:
        roots=rootmap[p]
    assert len(set(roots))==len(roots) and all((x**6+65)%p==0 for x in roots)
    if 390%p:assert len(roots)==math.gcd(6,p-1)
    m=p
    for k in range(1,e):
        if 390%p:
            roots=[x+m*((-(x**6+65)//m)*pow(6*x**5,-1,p)%p) for x in roots]
        else:
            roots=[x+j*m for x in roots for j in range(p) if ((x+j*m)**6+65)%(m*p)==0]
        m*=p
    assert all((x**6+65)%m==0 for x in roots)
    return m,roots


def classes(fs,rootmap):
    modulus=1;rr=[0]
    for p,e in fs:
        q,root=local(p,e,rootmap);inv=pow(modulus,-1,q)
        rr=[a+modulus*((b-a)*inv%q) for a in rr for b in root];modulus*=q
    assert len(rr)==len(set(rr)) and all((pow(x,6,modulus)+65)%modulus==0 for x in rr)
    return modulus,rr


def reduce_lattice(N,r,v_step=1):
    # Work in (u,y)=(u,2v), so the two sides of the bounding rectangle have comparable length.
    a,b=(N,0),((r*v_step)%N,2*v_step)
    def norm(v):return v[0]**2+v[1]**2
    while True:
        if norm(a)>norm(b):a,b=b,a
        dot=a[0]*b[0]+a[1]*b[1];n=norm(a)
        if 2*abs(dot)<=n:break
        t=(2*dot+n)//(2*n)
        b=(b[0]-t*a[0],b[1]-t*a[1])
    if a[0]*b[1]-a[1]*b[0]<0:b=(-b[0],-b[1])
    assert a[0]*b[1]-a[1]*b[0]==2*N*v_step
    assert all(y%2==0 and (x-r*(y//2))%N==0 for x,y in (a,b))
    assert all(abs(z)<2**60 for v in (a,b) for z in v)
    return *a,*b


def controls():
    from sympy import factorint
    result=[]
    for u,v,t in CONTROLS:
        n,rem=divmod(u**6+65*v**6,t**6);assert rem==0 and math.gcd(u,v)==1
        fac=[(int(p),int(e)) for p,e in factorint(n).items()];assert all(e<6 for p,e in fac)
        result.append([-u,-v,n,n,fac,[]])
    for n in [1,66,129,4161]:
        fac=[(int(p),int(e)) for p,e in factorint(n).items()]
        result.append([0,-n,n,n,fac,[]])
    return result


def prepare(rows,name,gp,base,stretch):
    m=gp_roots(gp,{p for _,_,_,_,fs,_ in rows for p,e in fs});counts=[]
    file=ROOT/(name+'.in')
    with file.open('w') as out:
        print(len(rows),file=out)
        for f,a,D,N,fs,_ in rows:
            assert math.prod(p**e for p,e in fs)==N
            h,ok=integer_nthroot(D//N,6);assert ok and D==N*h**6
            n,rr=classes(fs,m);assert n==N
            if f>0:assert f**6-65*a**6==D
            T=max(base,stretch*int(integer_nthroot(N,3)[0]));U=int(integer_nthroot(N*T**6,6)[0]);V=int(integer_nthroot(N*T**6//65,6)[0]);
            assert max(U,2*V)<2**62
            v_step=1
            for p,q in ((3,9),(7,7)):
                six={pow(j,6,q) for j in range(q)}
                if not any((x+65*y)%q in {N*s%q for s in six} for x in six for y in six if y%p):v_step*=p
            print(f,a,N,h,T,U,V,v_step,len(rr),file=out)
            for r in rr:print(r,*reduce_lattice(N,r,v_step),file=out)
            counts.append([f,a,N,T,U,V,len(rr)])
    print(name,'targets',len(rows),'CRT lattices',sum(s[-1] for s in counts),'min/max denominator bounds',min(s[3] for s in counts),max(s[3] for s in counts),flush=True)
    (ROOT/(name+'-bounds.json')).write_text(json.dumps(counts,separators=(',',':'))+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('gp');ap.add_argument('--input',type=Path);ap.add_argument('--name',default='search');ap.add_argument('--bound',type=int,default=12);ap.add_argument('--relative',type=int,default=0)
    args=ap.parse_args();assert args.bound>=1 and args.relative>=0
    if args.input:
        rows=[json.loads(l) for l in args.input.read_text().splitlines()]
        prepare(rows,args.name,args.gp,args.bound,args.relative)
    else:
        prepare(controls(),'controls',args.gp,12,0)
