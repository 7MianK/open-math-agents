"""An independent prime-power screen for free slope, including bad reduction."""
import math,json
from pathlib import Path
from run import source
ROOT=Path(__file__).parent

def masks(p,k,d,seeds):
    q=p**k
    cubes={d*pow(z,3,q)%q for z in range(q)}
    aa={(1+pow(r,6,q))%q for r in range(q) if (1+pow(r,3,q))%q in cubes}
    powers={pow(t,6,q) for t in range(q)}
    nonunits={pow(t,6,q) for t in range(0,q,p)}
    rhs={(a*h+t)%q for a in aa for h in powers for t in powers}
    sums={(a+t)%q for a in aa for t in powers}
    extra={n for n in set(s%q for s in seeds) if any(n*w%q in sums for w in nonunits)}
    return sum(1<<i for i,n in enumerate(seeds) if n%q in rhs|extra)
def main():
    j=json.loads((ROOT/'jobs.json').read_text());S=[n for n,c in source()]
    prior={a['d']:int(a['surviving_mask'],16) for a in json.loads((ROOT/'free-scale.json').read_text())}
    tests=[(2,9),(3,6),(5,3),(7,3),(13,2),(19,2),(31,2),(37,2),(43,2),(61,1),(67,1),(73,1),(79,1),(97,1),(103,1)]
    out=[]
    for row in j:
        if row['tag']!='catalogue' or row['rank']==0:continue
        d=row['d'];alive=(1<<len(S))-1;init=prior[d];log=[]
        for p,k in tests:
            a=masks(p,k,d,S);alive&=a
            log.append([p,k,hex(a)])
        surv=alive&init
        out.append(dict(d=d,local_survive=alive.bit_count(),joint_survive=surv.bit_count(),masks=log,surviving_mask=hex(surv)))
        print(d,init.bit_count(),alive.bit_count(),surv.bit_count(),flush=True)
    (ROOT/'local-scale.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':main()
