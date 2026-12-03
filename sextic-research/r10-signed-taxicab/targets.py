from pathlib import Path
import json,math,subprocess
from sympy import primerange
from pencil import values
here=Path(__file__).resolve().parent;gp='/tmp/sextic-pari/usr/bin/gp'
rows=json.loads((here/'gaussian.json').read_text())
for u,v,fac,n,R in rows:
    assert n>0 and (R//n)>0 and R%n==0
    primes=[p for p,e in fac]
    code=f'P={primes};print(vector(#P,i,isprime(P[i])));addprimes(P);\nN={n};E=ellinit([0,N^3]);M=ellminimalmodel(E);print(elltors(M)[1..2]);print(ellrank(M));\n'
    try:
        cp=subprocess.run([gp,'-fq','-s','256M'],input=code,text=True,capture_output=True,timeout=100)
        print(u,v,'primes,torsion,rank:',cp.stdout.strip().splitlines(),cp.stderr[:80],flush=True)
    except subprocess.TimeoutExpired as ex:print(u,v,'timeout',(ex.stdout or b'').decode()[:100],flush=True)
    assert n%8==2 and n%9 in (1,2)
    for p in primerange(5,401):
        if p%4==1:continue
        assert n%p and n%p in values(p),(u,v,p)
    assert all(p%4==1 for p,e in fac if p>2)
