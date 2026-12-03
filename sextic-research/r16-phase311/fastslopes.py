"""Vectorized prime-power charts and exact real bound for many relative slopes."""
from pathlib import Path
from sympy import primerange
from slopes import locally, norm_ok, local_table
import numpy as np
import sys

def build(p,q):
    fixed_c=[locally(i,1,p,q) for i in range(q)]
    fixed_f=[locally(1,i,p,q) if i%p==0 else False for i in range(q)]
    table=np.zeros((q,q),dtype=np.bool_);fs=np.arange(q)
    good=fs%p!=0
    inv=np.array([pow(f,-1,q) if f%p else 0 for f in range(q)])
    aa=np.array(fixed_c);bb=np.array(fixed_f)
    for c in range(q):
        if c%p:table[c]=aa[fs*inv[c]%q]
        else:table[c,good]=bb[c*inv[good]%q]
    assert all(table[c,f]==locally(f,c,p,q) for c in range(0,q,12) for f in range(0,q,11) if f%p or c%p)
    local_table.cache_clear()
    return q,table

def real_min(c,h):
    lo=c;hi=h+1
    while lo+1<hi:
        mid=(lo+hi)//2
        if 9*(mid**6-2*c**6)<(mid*mid+c*c)**3:lo=mid
        else:hi=mid
    return hi

def run(h,path):
    primes=[(19,19),(31,31),(43,43),(7,343),(3,243),(2,256),(11,121),(13,169),(19,361),(5,125),(17,289)]
    primes += [(p,p) for p in primerange(5,255) if p not in (7,19,31,43,11,13,5,17)]
    tabs=[build(p,q) for p,q in primes]
    valid=total=0
    with path.open('w',buffering=1) as out:
        for c in range(84,h+1,84):
            fs=np.arange(real_min(c,h),h+1)
            for q,t in tabs:
                if not len(fs):break
                fs=fs[t[c%q,fs%q]]
            fs=fs[np.gcd(fs,c)==1]
            total+=len(fs)
            for v in fs:
                f=int(v)
                if norm_ok(f,c):
                    valid+=1;print(f,c,file=out)
    print('max F',h,'after finite places',total,'after split norms',valid)
if __name__=='__main__':run(int(sys.argv[1]),Path(sys.argv[2]))
