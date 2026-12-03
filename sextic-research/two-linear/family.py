"""A positive primitive progression soluble at every place."""
import json
import math
from pathlib import Path
from regions import local,vunit,ANISO

def progression(row):
    f,a,b,n=row
    k=42**6*n
    primes=(2,3)+ANISO
    exponents={p:vunit(k,p)[0]+({2:3,3:2}.get(p,1)) for p in primes}
    step=math.lcm(b,math.prod(p**e for p,e in exponents.items()))
    examples=[]
    for i in [0,1,2,10**30]:
        x=a+i*step
        t=(x+b)**6-x**6-b**6
        assert t%(42**6)==0 and math.gcd(x,b)==1
        assert all(local(t//42**6,p) for p in primes)
        examples.append(dict(parameter=i,a=x,b=b,f=x+b))
    return dict(seed_a=a,seed_b=b,local_exponents=exponents,step=step,examples=examples)
if __name__=='__main__':
    j=json.loads(Path('five-million.json').read_text())
    print(json.dumps(progression(j['rows'][0]),indent=2))
