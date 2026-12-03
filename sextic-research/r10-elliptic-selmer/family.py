"""Fixed-sum scans across the published 437 normalized residuals."""
from collections import Counter
import json
import sys
from pathlib import Path

from sieve import ROOT, run, generate, models
from ramified import gp_roots

sys.path.insert(0,str(ROOT.parent/'r9-fixed-new'))
from short import pols,possible,seeds


def initial(a,b):
    q0=a**6+32*b**6
    screen=[(7,49),(13,13),(19,19),(31,31),(3,729),(2,1024),(37,37),(43,43),(61,61),(67,67),(73,73),(79,79),(97,97),(103,103),(109,109),(127,127),(139,139),(151,151),(157,157),(163,163),(181,181),(193,193),(199,199)]
    remaining=list(range(len(seeds)));logs=[]
    for p,q in screen:
        vals={f for f,g in pols(a,b,p,q)}
        excluded=[i for i in remaining if not vals&possible(seeds[i][0],p,q)]
        remaining=[i for i in remaining if i not in excluded]
        logs.append([p,q,excluded])
    before=remaining[:]
    special={} 
    for i in before:
        n,ps,es=seeds[i]
        for p,e in zip(ps,es):
            if p<=3 or not e%6:continue
            if p not in special:
                special[p]=gp_roots([q0,0,15*a**4,0,15*a*a,0,1],p)
            if not special[p]:
                remaining.remove(i);logs.append([p,p,[i]]);break
    return dict(a=a,b=b,run='local',survivors=remaining,generic_test_count=len(screen),eliminations=logs,seed_roots={str(k):v for k,v in special.items()})


if __name__=='__main__':
    a,b=map(int,sys.argv[1:3]) if len(sys.argv)>1 else (7,8)
    res=initial(a,b)
    outfile=ROOT/('family-local.json' if (a,b)==(7,8) else f'family-local-{a}-{b}.json')
    outfile.write_text(json.dumps(res,separators=(',',':'))+'\n')
    print(len(res['survivors']),res['survivors'])
