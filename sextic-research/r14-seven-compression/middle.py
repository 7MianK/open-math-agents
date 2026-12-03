"""Replace two source coordinates by their rational midpoint or half-difference, then recover two free coordinates."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from math import gcd,prod
import json,sys,shutil
from sources import data,root
from classify import partial
from descend import descent,go
def job(path):
    case=[];kmap={};cnt=Counter()
    for row,(F,aa) in enumerate(data(path)):
        for jj in combinations(range(7),5):
            xx=tuple(aa[i] for i in jj);K=sum(v**6 for v in xx)
            for i,j in combinations(range(5),2):
                for sign in [1,-1]:
                    z=abs(xx[i]+sign*xx[j])
                    if not z:
                        cnt['zero']+=1;continue
                    if z in [2*a for a in xx]:
                        cnt['unchanged']+=1;continue
                    H=64*K-z**6
                    if H<=0:
                        cnt['nonpositive']+=1;continue
                    h=gcd(z,*(2*a for a in xx));H//=h**6
                    cnt['tested']+=1
                    kmap.setdefault(H,[0,[row,F,jj,i,j,sign,h]]);kmap[H][0]+=1
                    if not partial(H):case.append(H)
    gp=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
    cands=sorted(set(case));print('tested',dict(cnt),'distinct',len(kmap),'partial pass',len(case),'distinct partial',len(cands),flush=True)
    fs=descent.factors(gp,cands)
    des={};ct=Counter();live=[]
    for H in cands:
        f=fs[H]
        if any(p%4==3 and e%6 for p,e in f):continue
        nf=[(p,e%6) for p,e in f if e%6];n=prod(p**e for p,e in nf)
        des.setdefault(n,[nf,0,[]]);des[n][1]+=kmap[H][0];des[n][2].append([H,kmap[H]])
    descent.certify_primes(gp,{p for f in fs.values() for p,e in f})
    print('locally soluble classes',len(des),'incidences',sum(v[1] for v in des.values()),flush=True)
    (root/'middle-input.json').write_text(json.dumps(des,separators=(',',':'))+'\n')
    with (root/'middle-certs.jsonl').open('w') as out:
        for n,(nf,m,src) in des.items():
            rr=go(n,nf);g,d,j=rr[1:];out.write(json.dumps(rr,separators=(',',':'))+'\n')
            if not any(r is None for a,b,r in g):ct['Gaussian']+=1
            elif not any(r is None for a,b,r in d):ct['rational split']+=1
            elif not any(any(z is None for a,b,z in G) and any(z is None for a,b,z in H) for _,_,G,H in j):ct['Gaussian/Eisenstein']+=1
            else:live.append(n)
    print('global outcomes',ct,'remaining',len(live),live,flush=True)
if __name__=='__main__':job(Path(sys.argv[1]))
