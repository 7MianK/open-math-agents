"""Couple both elliptic 2-Selmer classes to each surviving cubic-form cover."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from functools import lru_cache
from math import isqrt,gcd
from pathlib import Path
from fractions import Fraction
import json,sys
from sympy import primerange,sqrt_mod
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'r9-free-ratio-descent'
# Import the established Galois two-cover / evaluation implementation outside the module search path.
import importlib.util
spec=importlib.util.spec_from_file_location('tworoot',HERE.parent/'r10-elliptic-selmer'/'sieve.py')
tworoot=importlib.util.module_from_spec(spec);spec.loader.exec_module(tworoot)
sys.path.insert(0,str(OLD))
from descent_ratio import SEEDS
from sieve import cube_symbol

def generate(model):
    import subprocess
    a2,a4,a6=model
    code=f"""E=ellinit([0,{a2},0,{a4},{a6}]); T=ellrankinit(E); C=ell2cover(T);
pols(z)={{my(h=z[1],a=substpol(simplify(z[2][1]*y^2),y^2,h),b=substpol(simplify(z[2][2]*y^3),y^2,h),m=lcm([denominator(h,1),denominator(a,1),denominator(b,1)]));[Vecrev(h*m^2),Vecrev(a*m^2),Vecrev(b*m^3)]}};
print(vector(#C,i,pols(C[i])));
"""
    proc=subprocess.run([tworoot.GP,'-fq','-s','192M'],input=code,text=True,capture_output=True,timeout=95)
    assert not proc.stderr and proc.returncode==0,proc.stderr
    cs=json.loads(proc.stdout)
    tworoot.check_polynomials(model,cs)
    return dict(model=model,covers=cs)

def signatures(r,js,p,curves):
    n,d,H=r['N'],r['D'],r['H'];h=isqrt(H//d)
    if 6*n*H%p==0:return None
    bs=[tworoot.local_basis(c,p) for c in curves]
    if any(bb is None for bb in bs):return None
    groups=[[set() for s in range(8)] for i in range(2)]
    for i,bb in enumerate(bs):
        for j,s in enumerate(bb[0]):groups[i][s].add(j)
    def sig(point,i):return tworoot.signature(point,bs[i][1],curves[i]['model'],p)
    six=tworoot.powers(p)[1]; six={n*w%p for w in six}
    rr0=sqrt_mod(-d,p); rr=None if rr0 is None else int(rr0)
    ps=[]
    for v in range(p):
        if (pow(v,6,p)+H)%p not in six:continue
        pt1=n*v*v%p;pt2=None if v==0 else n*H*pow(v,-2,p)%p
        ps.append((v,sig(pt1,0),sig(pt2,1)))
    if 1 in six:ps.append((None,sig(None,0),sig(0,1)))
    def chi(x):return pow(x%p,(p-1)//3,p)
    def compare(j,v):
        a,b,t=r['reps'][j]
        if (t*(a*a+d*b*b))%p==0:return True
        # In the generic/inverse charts any highest valuation term at a pole is v^3.
        c=1 if v is None else pow(v,3,p);g=0 if v is None else h
        if rr is not None:
            if p%3!=1:return True
            return all(((c+sg*g*rr)%p==0 or chi((c+sg*g*rr)*t)==chi(a+sg*b*rr)) for sg in (1,-1))
        if p%3==1:return True # Norm is a cube, and norm induces an isomorphism of cube-class groups.
        return cube_symbol(c*t,g*t,-d%p,p)==cube_symbol(a,b,-d%p,p)
    out={}
    for j in js:
        sset={(s,t) for v,s,t in ps if compare(j,v)}
        out[j]={(m,n) for s,t in sset for m in groups[0][s] for n in groups[1][t]}
    return out

def run(key,js,limit):
    f,u,v=key
    r=json.loads((OLD/f'case-{f}-{u}-{v}.json').read_text())
    rank=[o for a,b,c,j,o in map(json.loads,(HERE/'quotient.log').read_text().splitlines()) if (a,b,c)==key]
    if any(type(o)==list and o[1]==0 for o in rank):return [key,'rankzero']
    path=HERE/f'coupled-{f}-{u}-{v}.json'
    if path.exists():curves=json.loads(path.read_text())['curves']
    else:curves=[generate([0,0,r['H']**j*r['N']**3]) for j in (1,2)]
    sizes=[2**len(c['covers']) for c in curves]
    live={j:{(m,n) for m in range(sizes[0]) for n in range(sizes[1])} for j in js}
    cuts=[]
    for p in primerange(5,limit+1):
        if not live:break
        data=signatures(r,list(live),int(p),curves)
        if data is None:continue
        changed={}
        for j in list(live):
            s=live[j]&data[j]
            if s!=live[j]:
                changed[j]=sorted(s)
                if s:live[j]=s
                else:del live[j]
        if changed:cuts.append([int(p),changed])
    support={j:sorted(s) for j,s in live.items()}
    path.write_text(json.dumps(dict(key=key,js=js,curves=curves,cuts=cuts,survivors=support),separators=(',',':'))+'\n')
    return [key,sizes,len(js),len(live),[len(s) for s in live.values()]]
if __name__=='__main__':
    js={}
    for row in json.loads((HERE/'local-good.json').read_text()):js.setdefault(tuple(row[:3]),[]).append(row[3])
    lim=int(sys.argv[1]) if len(sys.argv)>1 else 300
    with ThreadPoolExecutor(max_workers=3) as pool:
        fut=[pool.submit(run,k,v,lim) for k,v in js.items()]
        for f in as_completed(fut):
            try:print(json.dumps(f.result()),flush=True)
            except Exception as e:print('ERROR',repr(e),flush=True)
