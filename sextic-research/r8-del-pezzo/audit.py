"""Cross-check matrix image size and p-primary kernel counts via mod 2,3,4."""
import os,sys
from pathlib import Path
from collections import deque
from math import gcd
import sympy as sp
from sympy.polys.matrices import DomainMatrix
os.environ['BRAUER_PRIME']='229'
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ternary-brauer-r8'))
import picard
def kernel_factor(A,p,k):
    # Work over Z/p^k; a unit pivot can be cleared in its entire column and row.
    # When no unit pivot remains, factor p and recurse. Each variable has p lifts.
    mod=p**k; m,n=len(A),len(A[0])
    a=[[int(v)%mod for v in row] for row in A]
    i=0
    while i<n and i<m:
        pivot=next(((r,c) for r in range(i,m) for c in range(i,n) if a[r][c]%p),None)
        if pivot is None:break
        r,c=pivot
        a[i],a[r]=a[r],a[i]
        if c!=i:
            for row in a:row[c],row[i]=row[i],row[c]
        inv=pow(a[i][i],-1,mod)
        for r in range(i+1,m):
            t=a[r][i]*inv
            if t%mod:a[r][i:]=[(u-t*v)%mod for u,v in zip(a[r][i:],a[i][i:])]
        i+=1
    if i==n:return 1
    if i==m:return mod**(n-i)
    if k==1:return p**(n-i)
    return p**(n-i)*kernel_factor([[v//p for v in row[i:]] for row in a[i:]],p,k-1)
def checked(mats):
    I=sp.eye(20)
    stack=sp.Matrix.vstack(*(G-I for G in mats))
    rank=stack.rank(); free=20-rank
    gs=[DomainMatrix.from_Matrix(g).to_dense() for g in mats]
    Queue=deque([DomainMatrix.from_Matrix(I).to_dense()]); found=set()
    while Queue:
        h=Queue.popleft();key=tuple(tuple(r) for r in h.to_list())
        if key in found:continue
        found.add(key)
        Queue.extend(h*g for g in gs)
    bounds={}
    for p,k in [(2,1),(2,2),(3,1)]:
        bounds[p**k]=kernel_factor(stack.tolist(),p,k)//(p**(free*k))
    print('finite image',len(found),'fixed rank',free,'H1[2],H1[4],H1[3] sizes',bounds)
    assert len(found) in [24,72] and bounds[3]==1 and bounds[2]==bounds[4] in (2,8) and free==1
    return tuple([2]*(bounds[2].bit_length()-1)),free
picard.smith_group=checked
picard.run_all()
