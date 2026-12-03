"""All two-base ratios in each entire connected component of the catalogue graph."""
from collections import defaultdict,Counter
from itertools import combinations
from math import gcd
from sources import ROOT,mask
import json
def main():
    adj=defaultdict(set)
    for a,b in json.load((ROOT/'donors.json').open()):
        S=set(a+b)
        for x in S:adj[x]|=S
    used=set();rr=set();cc=[];pairs=0
    for v in sorted(adj):
        if v in used:continue
        S=set();front={v}
        while front:
            S|=front;nxt=set()
            for x in front:nxt|=adj[x]
            front=nxt-S
        used|=S;cc.append(len(S))
        for x,y in combinations(sorted(S),2):
            pairs+=1
            g=gcd(x,y);a,b=x//g,y//g;m=mask(a,b)
            if m is not None:rr.add((a,b,m,0))
    from closure import factor
    groups=Counter(factor(b)[-1] for a,b,m,_ in rr)
    print('components',len(cc),'pairs',pairs,'ratios',len(rr),'masks',dict(Counter(r[2] for r in rr)),
          'max layers',groups.most_common(7),flush=True)
    (ROOT/'connected.json').write_text(json.dumps(sorted(rr),separators=(',',':'))+'\n')
if __name__=='__main__':main()
