"""Search independently factored 3-isogeny coverings of the same Mordell twists."""
from itertools import product
from math import prod,isqrt
from seeds import ROOT,GP
from lattice import intervals
import subprocess,json,sys
def getlines(cmd):
    r=subprocess.run([GP,'-fq','-s','180M'],input=cmd,text=True,capture_output=True,check=True)
    assert not r.stderr,r.stderr
    return [json.loads(l) for l in r.stdout.splitlines()]
def compatible(a,b,c,part):
    for i,(m,n,k) in enumerate([(a,b,c),(b,a,c),(c,-a,b)]):
        for p,e in part[i]:
            if p%3==1 and pow((k*pow(n,-1,p))%p,(p-1)//3,p)!=1:return False
    cubes={0,1,8}
    return any((a*x+b*y-c*z)%9==0 for x,y,z in product(cubes,repeat=3) if x or y or z)
def run(bound,limit):
    data=json.loads((ROOT/'screened.json').read_text())[:limit]
    fs=getlines(''.join(f'f=factor({r[0]});print([Vec(f[,1]~),Vec(f[,2]~)]);\n' for r in data));jobs=[]
    for i,(r,(P,E)) in enumerate(zip(data,fs,strict=True)):
        for perms in product(range(3),repeat=len(P)):
            parts=[[(p,e) for p,e,j in zip(P,E,perms) if j==a] for a in range(3)]
            a,b,c=[prod(p**e for p,e in s) for s in parts]
            if not a<=b<=c or not compatible(a,b,c,parts):continue
            jobs.append((i,a,b,c,parts[2]))
    triples=sorted({(p,a%p,b%p) for i,a,b,c,pp in jobs for p,e in pp if p!=3})
    q=getlines(''.join(f'print(Vec(lift(polrootsmod({a}*x^3+{b},{p}))));\n' for p,a,b in triples))
    lut=dict(zip(triples,q,strict=True))
    meta=[];start=0
    for i,a,b,c,parts in jobs:
        M=1;rs=[0]
        for p,e in parts:
            if p==3:continue
            vals=lut[(p,a%p,b%p)];m=p**e
            if e==2:vals=[x+p*(-((a*x**3+b)//p)*pow(3*a*x*x,-1,p)%p) for x in vals]
            if not vals:break
            rs=[x+M*((y-x)*pow(M,-1,m)%m) for x in rs for y in vals];M*=m
        else:
            z=min(bound*isqrt(M),10**13)
            if not rs:continue
            j=len(meta);meta.append([i,a,b,c,M,z,len(rs)]);print('N',j,a,b,c)
            for r in rs:
                for l in intervals(M,r,z):print('L',*l)
    (ROOT/'three-cover-models.json').write_text(json.dumps(meta,separators=(',',':'))+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
