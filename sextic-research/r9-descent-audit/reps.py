"""Certify theoretical cube-class counts, membership, and pairwise distinction of the saved elements."""
import shutil
from pathlib import Path
from itertools import product
from concurrent.futures import ThreadPoolExecutor
from math import gcd,prod,isqrt
from functools import reduce
from subprocess import run
import json
from sympy import primerange,isprime,sqrt_mod,factorint

HERE=Path(__file__).resolve().parent;SOURCE=HERE.parent/'r9-survivor-genus2';GP=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp';N=131944506981915861938433

def valuation(n,p):
    assert n;v=0
    while n%p==0:n//=p;v+=1
    return v,n

def pari(cmd):
    o=run([GP,'-fq','-s','128M'],input=cmd,text=True,capture_output=True,check=True);assert not o.stderr,o.stderr;return list(map(json.loads,o.stdout.strip().splitlines()))

def verify(file):
    D=json.loads(file.read_text());a,b,d=D['a'],D['b'],D['d'];reps=D['alphas'];C=a*a+2*b*b;L=2*N*b*b;S=sorted(factorint(2*L*C)); assert d>3 and d*isqrt(C//d)**2==C and all(e==1 for e in factorint(d).values()); assert all(isprime(p) for p in S)
    setup=f'B=bnfinit(x^2+{d});S={S};pr=concat(vector(#S,n,idealprimedec(B,S[n])));'
    # For each saved representative factor its entire fractional principal ideal, not just its norm.
    # Store every valuation modulo three at S and the ideals of any support outside S.
    cmd=setup+'print([bnfcertify(B),B.tu[1],B.cyc]);for(i=1,#pr,P=pr[i];print([P.p,P.e,P.f,Vec(bnfisprincipal(B,P,0))]));\n'
    cmd+=f'R={reps};for(i=1,#R,A=(R[i][1]+R[i][2]*x)/R[i][3]; J=idealfactor(B,A); if(#select(j->!(J[j,1].p == 0) && !setsearch(Set(S),J[j,1].p) && J[j,2]%3!=0,[1..matsize(J)[1]]),error("outside support"));print(vector(#pr,j,idealval(B,A,pr[j])%3)));\n'
    head,*rest=pari(cmd);cert,unit,cyc=head;assert cert==1 and unit==2
    npr=len(rest)-len(reps);fields=rest[:npr];vectors=rest[npr:];assert all(len(v)==npr for v in vectors)
    rs=[];coords=[]
    for p in S:
        here=[x for x in fields if x[0]==p];nu,l=valuation(L,p);dm=valuation(C,p)[0];modes=[]
        if len(here)==2:
            assert dm%2==0;kap=dm//2+int(p==2)
            for u,v in product(range(3),repeat=2):
                if (u+v-nu)%3:continue
                # Unequal actual valuations have smaller exponent exactly kap. Equal actual
                # valuations have 2*r=nu (mod 6), and r<=kap.
                un=(u-kap)%3==0 or (v-kap)%3==0
                eq=(u==v and (2*u-nu)%6==0 and (p==2 or (2*kap-nu)%6==0 or pow(l%p,(p-1)//2,p)==1))
                if un or eq:modes.append((u,v))
        else:
            pp,e,f,c=here[0];modes=[(v,) for v in range(3) if (f*v-nu)%3==0 and (f==1 or nu%2==0)]
        rs.append(modes);coords.extend(x[3] for x in here)
    def principal_mod3(vs):return all(sum(u*g[j] for u,g in zip(vs,coords))%gcd(3,k)==0 for j,k in enumerate(cyc))
    allowed={sum(rr,()) for rr in product(*rs) if principal_mod3(sum(rr,()))};mult=prod(gcd(3,k) for k in cyc)
    from collections import Counter
    assert Counter(tuple(v) for v in vectors)=={v:mult for v in allowed}
    # Chebotarev not needed: exhibit finitely many diagnostic prime reductions which
    # distinguish each pair projecting to the same local valuation signature.
    keys=[tuple(v) for v in vectors];tests=[]
    for p in primerange(7,5000):
        if len(set(keys))==len(keys):break
        if p%3!=1 or p in S or pow(-d%p,(p-1)//2,p)!=1:continue
        r=int(sqrt_mod(-d,p))
        if any((g*g+d*j*j)*t%p==0 for g,j,t in reps):continue
        keys=[q+(pow((g+r*j)*pow(t,-1,p)%p,(p-1)//3,p),) for q,(g,j,t) in zip(keys,reps)]
        tests.append(p)
    assert len(set(keys))==len(reps)
    return dict(a=a,b=b,field=d,group=cyc,cubic_torsion=mult,signatures=len(allowed),reps=len(reps),separating=tests)
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        for row in pool.map(verify,sorted(SOURCE.glob('classes-*.json'))): print(json.dumps(row,separators=(',',':')),flush=True)
