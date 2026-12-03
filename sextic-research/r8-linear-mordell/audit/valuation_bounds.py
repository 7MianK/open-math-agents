from math import gcd
from itertools import count
from collections import Counter

def valuation(n,p):
    n=abs(n); assert n
    v=0
    while n%p==0:n//=p;v+=1
    return v

def valuations(n):
    if n<=1 or n%2==0:return None
    a=next((d for d in [-1,1] if (n-d)%4==0),0)
    b=next((d for d in [-1,1] if (n-d)%12==0),0)
    c=next((d for d in [-1,1] if (n-d)%10==0),0)
    if not all([a,b,c]):return None
    return (2+valuation(n-a,2),1+valuation(n-b,3),2+valuation(n-c,7))

def condition(n):
    v=valuations(n)
    if v is None:return None
    a,b,c=v
    if min(a,b)<5 or c<6 or c%6!=0:return None
    k=((a+1)%6,(b+1)%6)
    return k if max(k)<=1 else None

if __name__=='__main__':
    got={}
    for k in count(1):
        for n in [24010*k-1,24010*k+1]:
            key=condition(n)
            if key is not None and key not in got:
                got[key]=n;print(key,n,valuations(n))
        if len(got)==4:break
