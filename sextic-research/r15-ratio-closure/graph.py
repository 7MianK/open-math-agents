import sys,json
from collections import defaultdict,Counter
from math import gcd
from sources import mask,ROOT
def generate(depth):
    rows=json.load((ROOT/'donors.json').open());adj=defaultdict(set)
    for i,(a,b) in enumerate(rows):
        group=set(a+b)
        for x in group:adj[x]|=group
    counts=Counter();rr=set()
    for x in sorted(adj):
        found={x};front={x}
        for k in range(depth):
            nxt=set()
            for v in front:nxt.update(adj[v])
            nxt-=found
            for y in nxt:
                if y<=x:continue
                counts[k+1]+=1
                g=gcd(x,y);a,b=x//g,y//g;m=mask(a,b)
                if m is not None:rr.add((a,b,m,0))
            found|=nxt;front=nxt
            if not front:break
    return counts,sorted(rr)
if __name__=='__main__':
    k=int(sys.argv[1]);hist,rr=generate(k)
    (ROOT/f'graph{k}.json').write_text(json.dumps(rr,separators=(',',':'))+'\n')
    print(dict(hist),len(rr),Counter(v[2] for v in rr))
