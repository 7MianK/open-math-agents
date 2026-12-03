"""Refine projective disks using forced roots of p-adically normalized power forms."""
from local_joint import *
from sympy import Poly,Symbol,primerange,factorint
from fractions import Fraction
from math import gcd
from lift import frroot
from descent_ratio import SEEDS
X=Symbol('X')
def shift(f,x,m):
    return [sum(comb(i,j)*f[i]*x**(i-j) for i in range(j,len(f)))*m**j for j in range(len(f))]
def isunitpower(coef,k,p):
    return pow(int(coef)%p,(p-1)//gcd(k,p-1),p)==1
def forced(gs,p):
    # gs contains pairs (minimal valuation, normalized nonzero polynomial).
    shapes=[Poly.from_list(g[::-1],X,modulus=p) for v,g in gs]
    for k,(v,g),sh in zip((3,3,2),gs,shapes):
        if v%k:return sh
        unit,fac=sh.sqf_list()
        if all(e%k==0 for f,e in fac) and not isunitpower(unit,k,p):return sh
    f,g=shapes[:2]
    for e in (1,2):
        sh=f*g**e
        unit,fac=sh.sqf_list()
        if all(ei%3==0 for f,ei in fac) and not isunitpower(unit,3,p):return f*g
    return None
def sol(fs,p,depth=14):
    visits=0
    def tree(fs,z,h):
        nonlocal visits
        visits+=1
        status=[state(f,len(f)-1,z,h,p) for f in fs]
        if any(s is False for s,w in status):return False
        if all(w for s,w in status):return [z,h]
        if h==depth:return None
        m=p**h
        # If a modest nonroot residue works, its exact rational center is already a witness.
        gs=[]
        for f in fs:
            g=shift(f,z,m);v=min(val(x,p)[0] for x in g if x)
            gs.append((v,[x//p**v%p for x in g]))
        def simple(t):
            for (v,g),k in zip(gs,(3,3,2)):
                u=sum(co*t**j for j,co in enumerate(g))%p
                if not u or v%k or not isunitpower(u,k,p):return False
            return True
        for t in range(min(p,80)):
            if simple(t):return [z+t*m,h+1]
        sh=forced(gs,p)
        if sh is not None:
            ts=[int(i)%p for i in sh.ground_roots()]
        elif p<50000:
            ts=range(p)
        else:
            for t in range(80,2000):
                if simple(t):return [z+t*m,h+1]
            return None
        unresolved=False
        for t in ts:
            # Only zeros require recursion. A nonzero accepted unit settles this disk.
            unit=True;ok=True
            for (v,g),k in zip(gs,(3,3,2)):
                u=sum(co*t**j for j,co in enumerate(g))%p
                if not u:unit=False
                elif v%k or not isunitpower(u,k,p):ok=False;break
            if not ok:continue
            if unit:return [z+t*m,h+1]
            s=tree(fs,z+t*m,h+1)
            if s is not False and s is not None:return s
            if s is None:unresolved=True
        return None if unresolved else False
    r=tree([f[::-1] for f in fs],0,0)
    if isinstance(r,list):return ['point',*r,'finite']
    s=tree(fs,0,1)
    if isinstance(s,list):return ['point',*s,'infinite']
    return ['unresolved' if r is None or s is None else 'empty',visits]
def run():
    prev=json.loads((HERE/'local-small.json').read_text());excluded={tuple(t[:4]) for t in prev}
    allinfo=[]
    for r,j,fs in records():
        key=(r['F'],r['U'],r['V'],j)
        if key in excluded:continue
        a,b,t=r['reps'][j];d=r['D'];e=frroot(Fraction(a*a+d*b*b,t*t*r['N']),3)
        bad=sorted(set(SEEDS[r['N']])|set(map(int,factorint(r['H'])))|set(map(int,factorint(t*e.denominator*e.numerator))))
        tests=[p for p in bad if p>=5]
        ans={}
        for p in tests:
            result=sol(fs,p)
            ans[p]=result
            if result[0]!='point':print(key,p,result,flush=True)
            if result[0]=='empty':break
        allinfo.append([*key,ans])
    (HERE/'local-bad.json').write_text(json.dumps(allinfo)+'\n')
if __name__=='__main__':run()
