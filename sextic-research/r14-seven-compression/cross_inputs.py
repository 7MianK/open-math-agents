"""Generate triples to keep and base pools from the verified seven-summand source."""
from itertools import combinations
from math import gcd
from pathlib import Path
import sys
from sources import data,root
def main(fp):
    rows=list(data(fp))
    out=Path('/tmp/r14-cross.in')
    targets={}
    pools=[]
    for i,(f,aa) in enumerate(rows):
        for xx in combinations(aa,3):
            g=gcd(*xx);red=tuple(v//g for v in xx);k=sum(v**6 for v in red)
            targets.setdefault(k,(i,*red))
        source=[f,*aa];pool={2*x for x in source}
        for a,b in combinations(source,2):pool.update([a+b,abs(a-b)])
        pool.discard(0);pools.append(sorted(pool))
    with out.open('w') as f:
        print(len(targets),file=f)
        for k,t in targets.items():print(k,*t,file=f)
        print(len(pools),file=f)
        for p in pools:print(len(p),*p,file=f)
    print('source triplets',35*len(rows),'unique primitive targets',len(targets),'pools',len(rows),'size range',min(map(len,pools)),max(map(len,pools)))
if __name__=='__main__':main(Path(sys.argv[1]))
