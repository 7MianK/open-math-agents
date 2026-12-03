"""Independent finite-place certificates for the 28 balanced source curves."""
import argparse,json,subprocess
from math import gcd,prod
from pathlib import Path
from sympy import primerange
ROOT=Path(__file__).resolve().parent
def h(x,y):return x**6+y**6+(x+y)**6
def ord_p(v,p):
    e=0
    while not v%p:v//=p;e+=1
    return e,v
def main(gp):
    cases={}
    for f in ['candidates.jsonl','extended.jsonl']:
        for line in (ROOT/f).read_text().splitlines():
            a,b,n,ok,*data=json.loads(line)
            if ok:cases[a,b]=(n,*data)
    prime_set=set()
    for (a,b),(n,roots,ps,es) in cases.items():
        assert len(ps)==len(es) and len(set(ps))==len(ps) and all(e>0 for e in es)
        assert gcd(a,b)==1 and n==(a+b)**6-a**6-b**6==prod(p**e for p,e in zip(ps,es)) and n%42**6==0
        prime_set.update(ps)
    v=subprocess.run([gp,'-fq'],input=f'print(vecmin(apply(p->isprime(p),{sorted(prime_set)})));\n',text=True,capture_output=True,check=True)
    assert not v.stderr and v.stdout.strip()=='1',v
    for (a,b),(n,rr,ps,es) in cases.items():
        f=dict(zip(ps,es));large={p:t for p,e,t in rr}
        for p in {2,3,*primerange(5,401),*ps}:
            e,u=ord_p(n,p)
            if p in (2,3):
                m=8 if p==2 else 9
                assert any((h(t,1)-p**(e%6)*u)%(m*p**(e%6))==0 for t in range(m*p**(e%6)))
            elif e%6:
                roots=(large[p],) if p>400 else range(p)
                assert any(h(t,1)%p==0 and (t**5+(t+1)**5)%p for t in roots)
            elif p<=400:
                possible={u*pow(w,6,p)%p for w in range(1,p)}
                assert any(h(t,1)%p in possible or h(t,1)%p==0 and (t**5+(t+1)**5)%p for t in range(p)) or 2%p in possible
        assert f[2]%6==1
        assert not [p for p,e in f.items() if p%3==1 and e%6 in (2,4)]
    print(len(cases),'positive primitive input pairs; factors and',len(prime_set),'distinct PARI prime proofs verified')
    print('all finite conditions verified through 397 and at all other nonunit primes')
    print('each has v2(N)=1 mod 6 and no possible tame totally ramified cyclic cubic prime')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--gp',default='gp');main(p.parse_args().gp)
