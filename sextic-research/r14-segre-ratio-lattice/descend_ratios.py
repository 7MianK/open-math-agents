"""Give independently replayable all-height Gaussian and Eisenstein records on the selected fibres."""
from build import ROOT,GP,factors
from collections import Counter
from math import prod
import sys,json
sys.path.insert(0,str(ROOT.parent/'r14-seven-compression'))
import descend
from descent import certify_primes
def judge(ga,sp,joint):
    if all(z is not None for a,b,z in ga):return 'Gaussian'
    if all(z is not None for a,b,z in sp):return 'rational split'
    if not any(any(z is None for a,b,z in G) and any(z is None for a,b,z in H) for A,B,G,H in joint):return 'Gaussian-Eisenstein'
    return 'live'
def run():
    rows=json.loads((ROOT/'models.json').read_text()); small=json.loads((ROOT/'controls.json').read_text())
    controls=factors([r['k'] for r in small])
    pp=set( k for f in controls.values() for k in f )
    pp.update(p for *_,f,_ in rows for p,e in f);certify_primes(GP,pp)
    for n,fs in controls.items():
        _,ga,sp,js=descend.go(n,sorted(fs.items()))
        assert judge(ga,sp,js)=='live'
    counts=Counter();live=[]
    with (ROOT/'global.jsonl').open('w') as out:
        for f,e,a,b,n,fac,_ in rows:
            assert n==prod(p**t for p,t in fac)
            _,ga,sp,js=descend.go(n,fac);v=judge(ga,sp,js);counts[v]+=1
            if v=='live':live.append([f,e,a,b,n,fac])
            out.write(json.dumps([[f,e,a,b,n],v,ga,sp,js],separators=(',',':'))+'\n')
    (ROOT/'global-summary.json').write_text(json.dumps(dict(counts=counts,survivors=live),separators=(',',':'))+'\n')
    print(counts,'live',live)
if __name__=='__main__':run()
