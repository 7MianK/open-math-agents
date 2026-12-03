"""Enumerate every locally possible primitive linear pair in the first split interval."""
import argparse
import json
import math
from collections import Counter
from functools import cache

ANISO=(7,31,67,79,139,223)

def vunit(n,p):
    e=0
    while not n%p:
        n//=p
        e+=1
    return e,n

@cache
def triples(p):
    s={pow(x,6,p) for x in range(p)}
    return {(a+b+c)%p for a in s for b in s for c in s}

def local(n,p):
    e,u=vunit(n,p)
    if p==2:return (e%6==0 and u%8 in (1,3)) or (e%6==1 and u%4==1)
    if p==3:return (e%6==0 and u%9 in (1,2)) or (e%6==1 and u%3==1)
    return e%6==0 and u%p in triples(p)

def candidates(bound):
    if bound>3**5*7**6:
        raise ValueError('the 3- and 7-divisible bases may coincide at higher bounds')
    for a in range(7**6,bound,7**6):
        if not a%3 or vunit(a,7)[0]%6:continue
        for b in range(3**5,bound-a+1,3**5):
            if b%7==0 or (a+b)%2==0 or math.gcd(a,b)>1:continue
            yield a,b

def run(bound):
    rows=[];counts=Counter()
    for a,b in candidates(bound):
        counts['split_pairs']+=1
        f=a+b
        r=f**6-a**6-b**6
        n,rem=divmod(r,42**6)
        if rem:continue
        counts['integral_residual']+=1
        if any(not local(n,p) for p in (2,3,7)):continue
        counts['at_2_3_7']+=1
        if any(not local(n,p) for p in ANISO[1:]):continue
        rows.append((f,a,b,n))
    return dict(bound=bound,counts=counts,rows=sorted(rows))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('bound',type=int)
    j=run(p.parse_args().bound)
    print(json.dumps(j,separators=(',',':')))
