"""Check all local places for the 126,252,271 diagonal sextic."""
from seeds import ROOT, GP
from itertools import product
from sympy import primerange
import json,subprocess

def certify(A,B,F,fS,fT,name):
    S=A**6+B**6; T=F**6-S
    from math import prod
    for n,f in [(S,fS),(T,fT)]:
        assert prod(p**e for p,e in f.items())==n
    ps=sorted(fS|fT)
    r=subprocess.run([GP,'-fq'],input=f'print(apply(isprime,{ps}))\n',text=True,capture_output=True,check=True)
    assert json.loads(r.stdout)==[1]*len(ps)
    bad={}
    for p in fS:
        m={2:8,3:9}.get(p,p)
        assert F%p and T%m==pow(F,6,m)
        bad[p]=dict(choice='W=0, Z=1; sixth root of T',modulus=m,residue=F%m)
    for p in fT:
        assert S%p==pow(F,6,p) and p%4==1 and F%p
        # sqrt(-1)^6=-1. Multiply by F to solve X^6=-S mod p.
        from sympy.ntheory.residue_ntheory import sqrt_mod
        i=int(sqrt_mod(-1,p)); x=F*i%p
        assert (pow(x,6,p)+S)%p==0 and (6*x**5)%p!=0
        bad[p]=dict(choice='W=1, Z=0; Hensel in X',x=x)
    witnesses={}
    for p in primerange(5,398):
        if p in bad:continue
        pow6={pow(i,6,p):i for i in range(p)}
        candidate=None
        for z in range(2):
            for w in range(1 if z==0 else 0,p):
                v=(T*pow(z,6,p)-S*pow(w,6,p))%p
                if v in pow6:
                    x=pow6[v];candidate=[x,w,z];break
            if candidate:break
        assert candidate and max(candidate)>0
        assert any(g%p for g in [6*x**5,6*S*w**5,6*T*z**5])
        witnesses[p]=candidate
    out=dict(A=A,B=B,F=F,S=S,T=T,factor_S=fS,factor_T=fT,bad=bad,small_good=witnesses,large_good_prime_min=401)
    (ROOT/name).write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(len(witnesses),'small good places,',len(bad),'bad places')
if __name__=='__main__':
    certify(126,252,271,{2:6,3:12,5:1,7:6,13:1},{73:1,317:1,5877540941:1},'local-certificate.json')
    certify(42,168,877,{2:6,3:6,7:6,17:1,241:1},{37:1,733:1,853:1,19666241317:1},'breadth1000/local-certificate.json')
