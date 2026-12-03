"""Compute the rational-side 3-isogeny local upper bound via linear constraints over F3."""
from candidates import ROOT,S,D,d,ps
from isogeny import diagonal
from itertools import product
from math import prod
import json

def kernel_mod3(rows,ncols):
    m=[list(row) for row in rows];piv=[];j=0
    for i in range(ncols):
        k=next((k for k in range(j,len(m)) if m[k][i]%3),None)
        if k is None:continue
        m[j],m[k]=m[k],m[j]
        scale=pow(m[j][i],-1,3)
        m[j]=[scale*v%3 for v in m[j]]
        for k in range(len(m)):
            if k!=j:
                scale=m[k][i];m[k]=[(a-scale*b)%3 for a,b in zip(m[k],m[j])]
        piv.append(i);j+=1
    free=[i for i in range(ncols) if i not in piv]
    candidates=[]
    for v in product(range(3),repeat=len(free)):
        a=[0]*ncols
        for i,x in zip(free,v):a[i]=x
        for i,row in zip(piv,m):a[i]=-sum(row[j]*a[j] for j in free)%3
        candidates.append(a)
    return candidates
def classes(d,ps):
    matrix=[]
    for p in ps:
        if p%3!=1: continue
        e=2 if d%(p*p)==0 else 1
        t=next(pow(k,(p-1)//3,p) for k in range(2,p) if pow(k,(p-1)//3,p)!=1)
        idx={pow(t,j,p):j for j in range(3)}
        ch=lambda x:idx[pow(x%p,(p-1)//3,p)]
        matrix.append([(-ch(d//p**e) if q==p else e*ch(q))%3 for q in ps])
    linear=kernel_mod3(matrix,len(ps))
    kept=[]
    for v in linear:
        k=prod(p**j for p,j in zip(ps,v))
        assert all(diagonal((1,-k*k,-d*k),p) for p in ps)
        if diagonal((1,-k*k,-d*k),3):kept.append(k)
    return dict(split_matrix=matrix,linear_candidates=len(linear),at_three=len(kept),classes=kept)
if __name__=='__main__':
    r=classes(d,ps)
    (ROOT/'rational.json').write_text(json.dumps(r,separators=(',',':'))+'\n')
    print(r['linear_candidates'],r['at_three'])
