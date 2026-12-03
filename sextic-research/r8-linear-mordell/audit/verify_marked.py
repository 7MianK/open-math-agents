from pathlib import Path
from collections import Counter
import json
from itertools import count
from marked import local,matches,MODELS
from valuation_bounds import condition,valuations,valuation

def units(a,b,p,mod):
    ea,eb=valuation(a,p),valuation(b,p)
    return ((ea-eb)%6,(a//p**ea)*pow(b//p**eb,-1,mod)%mod)

def main():
    table=json.loads((Path(__file__).resolve().parents[2]/'two-linear'/'ratio-descent.json').read_text())
    groups=Counter()
    for case in table['cases']:
        sigma=sum(x**6 for x in case['shape'])
        for a,b,c,obstruction in case['assignments']:
            if c!=6 or obstruction:continue
            groups[valuation(sigma,2),valuation(sigma,3)]+=1
            for p,(_,_,_,mod) in MODELS.items():
                assert units(sigma,6,p,mod) in (units(a,b,p,mod),units(b,a,p,mod))
    assert sum(groups.values())==189
    found={}
    first_marked=None
    for j in count(1):
        for n in (24010*j-1,24010*j+1):
            key=condition(n)
            if key is not None:
                found.setdefault(key,n)
                if first_marked is None and matches(n):
                    first_marked=n
        if len(found)==4 and first_marked is not None:break
    assert first_marked==15558479
    assert found=={(0,0):456191,(0,1):7323049,(1,0):15102289,(1,1):46675439}
    for key in sorted(groups):
        n=found[key]
        print('v2,v3(sigma)',key,'assignments',groups[key],'first valuation-admitted |n|',n,'base valuations',valuations(n))
    print('first |n| passing 2,3,7 unit and valuation conditions',first_marked)
    print('normalized residual valuation and unit',[(p,local(first_marked,p)) for p in MODELS])

if __name__=='__main__':main()
