from itertools import product
from functools import cache
from collections import Counter
from math import gcd,prod
import sys,time
from four import Four,PS
from search import targets
ROOTS={p:[i for i in range(p**6) if pow(i,6,p**6)==1] for p in PS}
def crt(res,mods):
    n=prod(mods)
    return sum(a*(n//m)*pow(n//m,-1,m) for a,m in zip(res,mods))%n

class Search:
    def __init__(self,upper):
        self.four=Four(upper);self.stats=Counter()
    def feasible(self,F,Smax):
        usable=set()
        for j,p in enumerate(PS):
            for s,x,mask,_,_ in self.four.engine.unit[j].get(pow(F,6,p**6),()):
                if s>=Smax:break
                if all(not (mask>>h&1) or pow(F,6,q**6)==s%q**6 for h,q in enumerate(PS)):
                    usable.add(mask)
        covers={0}
        for m in usable:
            covers|={c|m for c in covers if not m&c}
        return covers
    def check(self,F,lo,hi,target=None):
        assert gcd(F,42)==1 and 1<=lo<=hi<F
        f6=F**6 if target is None else target
        assert target is None or (target-F**6)%42**6==0
        feasible=self.feasible(F,f6-lo**6);hits=[]
        self.stats['F windows']+=1;self.stats['all X']+=hi-lo+1
        if F%19==0 and target is None:return []
        for mask in range(8):
            if (mask^7) not in feasible:continue
            mods=[p**6 if mask>>j&1 else p for j,p in enumerate(PS)]
            residues=[[(F*z)%m for z in ROOTS[p]] if mask>>j&1 else [0] for j,(p,m) in enumerate(zip(PS,mods))]
            if F%13==0 and target is None:
                mods.append(13);residues.append([0])
            step=prod(mods)
            for rr in product(*residues):
                r=crt(rr,mods)
                for x in range(lo+(r-lo)%step,hi+1,step):
                    self.stats['passed coupled unit masks']+=1
                    S=f6-x**6
                    for ys in self.four.solve(S):
                        arr=tuple(sorted(ys))+(x,)
                        assert sum(z**6 for z in arr)==f6
                        hits.append(arr); self.stats['positive witnesses']+=1; print("PLANTED" if target is not None else "FOUND",F,arr,flush=True)
        return hits
def experiment(kind):
    start=time.monotonic()
    if kind.startswith("near"):
        width=int(kind[4:]);listed=[r[0] for r in targets(10**25,10**60,1500)]
        S=Search(10**60)
        for F in listed:S.check(F,F-width,F-1)
    elif kind.startswith("middle"):
        width=int(kind[6:]);listed=[r[0] for r in targets(10**25,10**60,1500)]
        S=Search(10**60)
        for F in listed:S.check(F,F//2,F//2+width-1)
    elif kind.startswith("full"):
        n=int(kind[4:]);S=Search(n)
        for F in range(n-100,n+1):
            f=F
            for p in PS:
                while f%p==0:f//=p
            if f>1:S.check(f,1,f-1)
            S.stats['original feasible X before reduction']+=F-1
    else:raise ValueError(kind)
    S.stats['positive witnesses']+=0
    print(kind,dict(S.stats),dict(S.four.queries),round(time.monotonic()-start,2))
if __name__=='__main__':experiment(sys.argv[1])
