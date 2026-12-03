"""Concrete new locally soluble twist with the fixed class of row 3."""
from pathlib import Path
from sympy import primerange, isprime
import json,math,sys,subprocess
from fractions import Fraction
paths=Path(__file__).resolve().parent
data=paths.parent/'ternary-brauer-r8'/'factors.jsonl'
n,ps,es=json.loads(data.read_text().splitlines()[3])
assert es==[1,1,1] and ps[:2]==[3,19]
q=ps[-1]
places=sorted(set(primerange(2,65))|set(ps))
M=math.prod(p**(3 if p==2 else 2 if p==3 else 1) for p in places)
assert M%132==0
k=next(k for k in range(1,10000) if isprime(k*M+1))
ell=k*M+1
gp=subprocess.run([sys.argv[1],'-fq'],input=f'print(isprime({ell}));\n',
                  text=True,capture_output=True,check=True)
assert not gp.stderr and gp.stdout.strip()=='1'
assert all(ell%p==1 for p in places) and ell%8==1 and ell%9==1
assert pow(-33,(ell-1)//2,ell)==1 and math.gcd(n,ell)==1
print('N0',n)
print('obstructing q',q)
print('protected primes',places)
print('M',M)
print('new prime ell=kM+1',ell,'k',k)
print('new squarefree twist',n*ell)
