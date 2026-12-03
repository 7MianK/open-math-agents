"""Verify modular root completeness and the signed reconstruction lemma."""
import json,math
from recover import *
def divp(x,y,p):
    w=x[:];y=y[:]
    while w and len(w)>=len(y):
        c=w[-1]*pow(y[-1],-1,p)%p;k=len(w)-len(y)
        for j,v in enumerate(y):w[k+j]=(w[k+j]-c*v)%p
        while w and w[-1]==0:w.pop()
    return w
def degroots(a,b,p):
    f=[(a**6+32*b**6)%p,0,15*a**4%p,0,15*a*a%p,0,1]
    def mul(x,y):
        if not x or not y:return []
        t=[0]*(len(x)+len(y)-1)
        for i,c in enumerate(x):
            for j,v in enumerate(y):t[i+j]=(t[i+j]+c*v)%p
        while t and not t[-1]:t.pop()
        return divp(t,f,p)
    g=[1];u=[0,1];k=p
    while k:
        if k%2:g=mul(g,u)
        u=mul(u,u);k//=2
    g.extend([0]*max(0,2-len(g)));g[1]=(g[1]-1)%p
    while g and not g[-1]:g.pop()
    while g:f,g=g,divp(f,g,p)
    return len(f)-1
def main():
    a,b=3,2;prs={p for row in SEEDS for p in kernel(*row)[1]};base=base_roots(a,b,prs)
    for p,z in base.items():assert len(set(z))==len(z)==degroots(a,b,p) and all(fh(a,b,i,1)%p==0 for i in z)
    trials=0
    for m in range(2,85):
        for z in range(m):
            got={(x,y) for x,y in cf(m,z) if 0<=x<a*y and 2*x*y<m and math.gcd(x,y)==1}
            brute={(x,y) for y in range(1,m+1) for x in range(0,min(a*y, (m-1)//(2*y)+1))
                   if (x-z*y)%m==0 and math.gcd(x,y)==1}
            assert got==brute;trials+=1
    ordinary=json.loads((ROOT/'sum-3-2.json').read_text())
    for old,r in zip(ordinary,SEEDS):
        if 'exclude' in old:
            p,e=old['exclude']
            if e>1:assert p**e<1000000 and not any(fh(a,b,j,1)%p**e==0 for j in range(p**e))
            else:assert base[p]==[]
        else:assert old==runone(a,b,*r,base)
    x=json.loads((ROOT/'controls.json').read_text())
    for p in x.values():
        for h in p['hits']:
            assert sum(F(c)**6 for c in h['physical'])==p['N']
    summary=dict(base_primes=len(prs),small_reconstruction_trials=trials,mandatory_excluded=sum('exclude' in r for r in ordinary))
    (ROOT/'audit.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary)
if __name__=='__main__':main()
