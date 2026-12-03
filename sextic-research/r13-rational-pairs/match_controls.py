"""Construct exact congruence-compatible planted totals for all seven missing-prime sets."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations_with_replacement,product
from math import prod,gcd
HERE=Path(__file__).resolve().parent
rec=[tuple(map(int,l.split())) for l in (HERE/'pairs-4000-100000.tsv').read_text().splitlines()]
ps=(2,3,7)
vc=[]
for p in ps:
    mod=p**6
    vc.append([r for r in range(1,mod) if pow(r,6,mod)==1])
def bases(mask,f):
    m=1;vals=[0]
    for j,p in enumerate(ps):
        exc=mask>>j&1;k=p**6 if exc else p
        vals=[a+m*((u-a)*pow(m,-1,k)%k) for a in vals for u in (vc[j] if exc else [0])]
        m*=k
    return sorted(x for z in vals for x in range((z*f)%m or m,f,m))
def controls():
    out=[]
    for mask in range(7):
        P=prod(p for j,p in enumerate(ps) if mask>>j&1);Q=42//P
        partial=[ms for ms in combinations_with_replacement(range(8),3) if not(ms[0]&ms[1] or ms[0]&ms[2] or ms[1]&ms[2]) and ms[0]|ms[1]|ms[2]==mask]
        partial.sort(key=lambda ms:max(i.bit_count() for i in ms))
        table=defaultdict(list)
        for r in rec:table[(P**6*r[0])%Q**6].append(r)
        for f in range(3001,168001):
            if gcd(f,42)!=1:continue
            key=pow(f,6,Q**6)
            if key not in table:continue
            stop=False
            for ms in partial:
                B=[bases(v,f)[:4] for v in ms]
                for a,b,c in product(*B):
                    if len({a,b,c})<3 or gcd(f,gcd(a,gcd(b,c)))!=1:continue
                    n,u,v,d=table[key][0];T=a**6+b**6+c**6+P**6*n
                    assert (T-f**6)%42**6==0
                    out.append((f,Q,T,*sorted((a,b,c)),n,u,v,d));stop=True;break
                if stop:break
            if stop:break
        else:raise ArithmeticError(Q)
    return out
if __name__=='__main__':
    z=controls()
    (HERE/'unrestricted-control-input.txt').write_text(''.join(' '.join(map(str,t))+'\n' for t in z))
    print(z)
