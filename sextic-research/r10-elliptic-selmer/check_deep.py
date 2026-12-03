"""Exact cubic-algebra checks of RAMIFIED Kummer classes; cross-check the two pairing radicals."""
import json
import re
import subprocess
from fractions import Fraction
from pathlib import Path
from sympy import Poly,symbols

from sieve import ROOT,GP
from ramified import gp_roots,prime,val,derivative
from verify import finite


def quartic_identity(row):
    a,b,n=(row[k] for k in ('a','b','N'))
    q=a**6+32*b**6;k=32*n
    pols=[[q,15*a**4,15*a*a,1],[q*q,15*a*a*q,15*a**4,1]]
    pr=[]
    for cv,poly in zip(row['curves'],pols):
        pr.append(f'th=Mod(y,Polrev({poly},y));')
        for H,A,B in cv['covers']:
            pr.append(f'U=Polrev({A})-{k}*th*Polrev({H}); h0=polcoef(U,0);u1=polcoef(U,1)/(2*h0);u2=(polcoef(U,2)/h0-u1^2)/2;print(U==h0*(1+u1*x+u2*x^2)^2);')
    r=subprocess.run([GP,'-fq'],input='\n'.join(pr)+'\n',text=True,capture_output=True)
    assert not r.stderr and len(r.stdout.splitlines())==sum(len(cv['covers']) for cv in row['curves']) and all(x=='1' for x in r.stdout.splitlines())


def verify_ramified(row,p):
    # Compare squareclasses at all 2-torsion roots. Here all test primes are small
    # enough to enumerate every affine c. A second-order Hensel lift handles the
    # simple ramification by enumerating the next digit only at the possible roots.
    a,b,n=(row[k] for k in ('a','b','N'))
    k=32*n;q=a**6+32*b**6
    assert k%p==0 and k%(p*p)!=0 and q%p
    fs=[[q,15*a**4,15*a*a,1],[q*q,15*a*a*q,15*a**4,1]]
    rs=[[t for t in range(p) if val(f,t)%p==0] for f in fs]
    assert all(derivative(f,t)%p for f,rr in zip(fs,rs) for t in rr)
    def mod_sig(z):
        v=0
        assert z
        while z%p==0:z//=p;v+=1
        return (v%2, int(pow(z%p,(p-1)//2,p)!=1))
    def lift(f,t,level=5):
        m=p
        for _ in range(level-1):
            t-=m*((val(f,t)//m)*pow(derivative(f,t),-1,p)%p)
            m*=p
        return t%m
    def finite_subgroup(points):
        out=[(0,)*(2*len(points[0]))] if points else []
        for pt in points:
            z=sum((list(pair) for pair in pt),[])
            out.extend([tuple(i^j for i,j in zip(x,z)) for x in out])
        return out
    local=prime(row,p)
    basis=[]
    for f,rr,cv,tt in zip(fs,rs,row['curves'],local['specializations']):
        vv=[]
        for (H,A,B),t in zip(cv['covers'],tt):
            coord=[val(A,t)-k*lift(f,r)*val(H,t) for r in rr]
            assert all(z%(p**5)!=0 for z in coord)
            vv.append([mod_sig(z) for z in coord])
        basis.append(finite_subgroup(vv) if vv else [(0,)*(2*len(rr))])
    sixth={pow(z,6,p) for z in range(1,p)}
    possible=set()
    for c in range(p):
        if val(fs[0],c*c)%p:continue
        assert c%p
        # v(f)=1 first. Higher possible v(f)=1+6j gives the same classes:
        # the nonmatching roots are fixed units, and the matching x-root class
        # equals that of the derivative by the elliptic curve equation.
        r=c*c%p
        for l in range(p):
            v=c+p*l
            if val(fs[0],v*v)//p*pow(k//p,-1,p)%p not in sixth:continue
            vals=[v*v, q*pow(v*v,-1,p**5)]
            char=[]
            for f,rr,u in zip(fs,rs,vals):
                cs=[mod_sig(k*(u-lift(f,x))) for x in rr]
                char.append(tuple(sum((list(v) for v in cs),[])))
            possible.add(tuple(char))
            break
    allowed=[[i,j] for i,s in enumerate(basis[0]) for j,t in enumerate(basis[1]) if (s,t) in possible]
    assert allowed==local['allowed']
    return dict(p=p,allowed=allowed)


def cassels(a,b,i):
    fn=f'fixed-{a}-{b}-{i}.json';row=json.loads((ROOT/fn).read_text())
    a2,a4,a6=row['curves'][0]['model']
    code=f'E=ellinit([0,{a2},0,{a4},{a6}]);T=ellrankinit(E);setdebug("ellrank",2);print(ellrank(T));\n'
    result=subprocess.run([GP,'-fq','-s','160M'],input=code,capture_output=True,text=True)
    assert result.returncode==0 and json.loads(result.stdout)==[1,1,2,[]]
    lines=result.stderr.splitlines()
    quartics=[list(map(int,Poly(line.split('Y^2 = ')[-1].replace('^','**'),symbols('x')).all_coeffs()[::-1]))
              for line in lines if 'reduced quartic: Y^2 = ' in line]
    H=[item[0] for item in row['curves'][0]['covers']]
    assert quartics[:3]==H and len(set(map(tuple,H)))==3
    mats=[line.split('Cassels Pairing: ')[1] for line in lines if 'Cassels Pairing: ' in line]
    assert len(mats)==1
    matrix=[[int(v.strip()) for v in rr.split(',')] for rr in mats[0].strip('[]').split(';')]
    radical=[j for j in range(8) if all(sum(v*((j>>z)&1) for z,v in enumerate(rr))%2==0 for rr in matrix)]
    assert not any(u in radical for u,v in row['remaining'])
    return dict(a=a,b=b,i=i,rank=json.loads(result.stdout),matrix=matrix,radical=radical,after_good_primes=row['remaining'])

if __name__=='__main__':
    r=json.loads((ROOT/'fixed-29-9-5.json').read_text())
    ctl=json.loads((ROOT/'control.json').read_text())
    for row in (r,ctl):quartic_identity(row)
    ram=verify_ramified(r,997);assert not ram['allowed']
    controls=[verify_ramified(ctl,p) for p in (37,2503)]
    assert all(c['allowed']==[[3,1]] for c in controls)
    proof=dict(ramified_exclusion=ram,ramified_controls=controls,cassels=[cassels(21,4,102),cassels(19,15,374)])
    (ROOT/'deep-audit.json').write_text(json.dumps(proof,separators=(',',':'))+'\n')
    print(proof)
