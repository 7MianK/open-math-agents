"""Full 2-Kummer localization at the large good prime that divides N."""
import itertools,json,math,subprocess
from sympy import sqrt_mod
from sieve import A,B,C,aa,bb,rows,ev,maps,ROOT
GP='/tmp/sextic-pari/usr/bin/gp'
def kappa(P,rs,p):
    if P is None:return 0
    x,y=P;v=0
    for j,r in enumerate(rs):
        z=x-r if (x-r)%p else math.prod(r-t for t in rs if t!=r)
        if pow(z%p,(p-1)//2,p)==p-1:v|=1<<j
    return v
def at(p):
    rad=int(sqrt_mod((B*B-4*C)%p,p));rs=[0,(-B+rad)*pow(2,-1,p)%p,(-B-rad)*pow(2,-1,p)%p]
    assert len(set(rs))==3
    basis=[];w=[]
    for q,xn,yn in maps:
        for z in range(300):
            v=sqrt_mod(ev(q,z,p),p)
            if v is None or v==0:continue
            v=int(v);P=(ev(xn,z,p)*pow(v,-2,p)%p,ev(yn,z,p)*pow(v,-3,p)%p)
            assert (P[1]**2-P[0]*(P[0]**2+B*P[0]+C))%p==0
            basis.append(kappa(P,rs,p));w.append([z,v,P]);break
    assert len(w)==3
    F=f'(x^2+{aa}^2)*(x^4+14*{aa}^2*x^2+{aa}^4)+32*{bb}^6'
    cmd=f'print(Vec(lift(polrootsmod({F},{p}))));\n'
    r=subprocess.run([GP,'-fq'],input=cmd,capture_output=True,text=True,check=True);assert not r.stderr
    cs=json.loads(r.stdout.strip());acceptable=set();points=[]
    for c in cs:
        g=541977*(aa*aa*(aa*aa+3*c*c)**2+32*bb**6)
        v=sqrt_mod(g%p,p)
        if v is None:continue
        P=(A*c*c%p,A*c*int(v)%p);assert (P[1]**2-P[0]*(P[0]**2+B*P[0]+C))%p==0
        acceptable.add(kappa(P,rs,p));points.append([c,int(v),P])
    glob=[j for j in range(8) if (sum_xor(basis,j)) in acceptable]
    return dict(p=p,roots=rs,cover_points=w,basis_kummer=basis,roots_F=cs,joint_points=points,classes=glob)
def sum_xor(b,j):
    h=0
    for k,x in enumerate(b):
        if j&(1<<k):h^=x
    return h
if __name__=='__main__':
    out=[at(p) for p in (19,75265061888692065153457)]
    alive=set(json.loads((ROOT/'sieve.json').read_text())['alive']['3'])
    for r in out:alive&=set(r['classes'])
    (ROOT/'ramified.json').write_text(json.dumps(dict(alive=sorted(alive),rows=out),indent=2)+'\n')
    print([(r['p'],r['basis_kummer'],r['classes']) for r in out],alive)
