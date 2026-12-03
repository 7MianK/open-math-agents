"""Collect exact and independently count the number of primitive sorted shapes."""
from math import comb
from collections import Counter
import sys,json
from pathlib import Path

def summarize(first,last,files):
    summary=Counter()
    by_filter=[Counter() for _ in range(3)]
    primitive={}
    for d in range(1,last+1):
        primitive[d]=comb(d+2,3)-sum(primitive[d//g] for g in range(2,d+1) if d%g==0)
    heights=set();filtered=set()
    for f in files:
        for l in Path(f).read_text().splitlines():
            w=l.split()
            if w[0] not in ('height','filter'):continue
            h=int(w[1])
            if not first<=h<=last:continue
            if w[0]=='height':
                stats={k:int(v) for k,v in zip(w[2::2],w[3::2])}
                assert h not in heights and stats['shapes']==primitive[h];heights.add(h)
                summary.update(stats)
            else:
                i=int(w[2]);stats={k:int(v) for k,v in zip(w[3::2],w[4::2])}
                assert (h,i) not in filtered;filtered.add((h,i));by_filter[i].update(stats)
    assert heights==set(range(first,last+1)) and len(filtered)==3*len(heights)
    return {'heights':[first,last], 'totals':dict(summary),'support':list(map(dict,by_filter))}
if __name__=='__main__':
    print(json.dumps(summarize(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3:]),indent=2))
