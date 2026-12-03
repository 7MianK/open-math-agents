"""Once Q=P+2S is forced, localize S in each of the eight 2-Selmer classes."""
import json
from sieve import *
P0=(9*A,-12*541977*A)
def test4(limit):
    n,ps,es=rows[3];alive=set(range(8));tr=[]
    for p in primerange(5,limit+1):
        if A*C*(B*B-4*C)%p==0:continue
        G=group(p)
        if not G:continue
        E,roots,H,covers,reps,cs=G;P=tuple(k%p for k in P0)
        assert P in E
        if n%p==0 and es[ps.index(p)]%6==0:continue
        ok=compatible(n,p,E,roots)
        pull={S for S in E if add(P,add(S,S,p),p) in ok}
        keep={j for j in range(8) if cs[j]&pull}
        if (new:=alive&keep)!=alive:
            tr.append(dict(p=p,order=len(E),fourth=len({add(T,T,p) for T in H}),compatible=len(ok),preimages=len(pull),classes=sorted(keep),joint=sorted(new),reps=reps))
        alive=new
        if not alive:break
    return dict(survive=sorted(alive),rows=tr)
if __name__=='__main__':
    r=test4(1500);(ROOT/'four.json').write_text(json.dumps(r,indent=2)+'\n');print(r['survive'],[(s['p'],s['joint']) for s in r['rows']])
