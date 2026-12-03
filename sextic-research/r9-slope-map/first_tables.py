"""Produce local tables used by the exact search for the first positive slope."""
import json
import sys
from sympy import primerange
from coupled import mask, powers, data
n=data()[0][0]
rows=[]
for p,m in [(2,128),(3,243),(7,49)]+[(p,p) for p in primerange(5,501) if p!=7]:
    if n%p==0 and n%p**6==0:raise ValueError
    _,_,reps=powers(p,m)
    fin,inv=mask(p,m,reps[n%m])
    total=m+m//p
    if len(fin)+len(inv)==total:continue
    # For a fixed b, a multiples of p are forbidden only if b also is one.
    table=[]
    for b in range(m):
        if b%p:table.append(''.join('1' if a*pow(b,-1,m)%m in fin else '0' for a in range(m)))
        else:table.append(''.join('1' if a%p and b*pow(a,-1,m)%m in inv else '0' for a in range(m)))
    rows.append(((len(fin)+len(inv))/total,m,table))
for _,m,table in sorted(rows):print(m,*table)
