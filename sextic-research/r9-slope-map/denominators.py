"""Pre-sieve positive denominators using the multiplicity-three fibre at infinity."""
import math,sys
from sympy import primerange
from coupled import data
from masks import root_count
n=data()[0][0]
bound=int(sys.argv[1])
ok=bytearray([1])*(bound+1)
for p in primerange(5,bound+1):
    if not n%p or root_count(n*pow(2,-1,p),p,6):continue
    q=p
    e=1
    while q<=bound:
        if e%3:
            for k in range(q,bound+1,q):
                if k%(p*q):ok[k]=0
        q*=p
        e+=1
with open(sys.argv[2],'w') as out:
    out.write(''.join(f'{i}\n' for i in range(1,bound+1) if ok[i]))
