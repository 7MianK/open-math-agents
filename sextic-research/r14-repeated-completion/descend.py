"""Complete the exact free-pair descents on two equal pairs and one singleton."""
import argparse,json,sys
from pathlib import Path
from collections import Counter
from math import prod
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'r13-free-pair'))
import descent,split,joint
def main():
    opts=argparse.ArgumentParser();opts.add_argument('label');opts.add_argument('--gp',default='gp');args=opts.parse_args()
    targets=[list(map(int,s.split())) for s in (ROOT/f'targets-{args.label}.txt').read_text().splitlines()]
    def parts(t):
        f,e=t[:2];return [f-e,f+e,f*f-f*e+e*e,f*f+f*e+e*e]
    partsf=descent.factors(args.gp,sorted({q for t in targets for q in parts(t)}-{1}))
    partsf[1]=[]
    descent.certify_primes(args.gp,{p for f in partsf.values() for p,e in f})
    counts=Counter(targets=len(targets));out=[]
    for t in targets:
        f,e,_,_,n=t;fac=Counter()
        for k in parts(t):fac.update(dict(partsf[k]))
        fac.subtract({2:7,3:6,7:6})
        assert all(v>=0 for v in fac.values()) and prod(p**v for p,v in fac.items())==n
        fs=sorted((p,v%6) for p,v in fac.items() if v%6)
        result={'f':f,'e':e,'n':n,'factors':sorted((p,v) for p,v in fac.items() if v)}
        bad=next((p for p,v in fs if p%4==3 or p==2 and v>1),None)
        if bad:result['inert']=bad;out.append(result);continue
        counts['everywhere_local']+=1
        g=[[a,b,descent.screen(a,b,fs)] for a,b in descent.allocations(fs)]
        result['gaussian']=g
        if not any(r is None for a,b,r in g):out.append(result);continue
        counts['gaussian_survivors']+=1;rows=[]
        N=prod(p**v for p,v in fs)
        for a,b in split.allocations(fs):
            reason=split.tryrow(a,b,fs,N==2);row=[a,b,reason];rows.append(row)
            if reason is not None:continue
            counts['joint_allocations']+=1
            gs=[[x,y,joint.test((x,y),b,True)] for x,y in descent.allocations([(p,v) for p,v in fs if a%p==0])]
            es=[[x,y,joint.test((x,y),a,False)] for x,y in joint.ereps([(p,v) for p,v in fs if b%p==0])]
            row.extend([gs,es])
            if any(w is None for x,y,w in gs) and any(w is None for x,y,w in es):
                counts['residual_allocations']+=1;print('unresolved',f,e,n,a,b,flush=True)
        result['rational_factors']=rows;out.append(result)
    path=ROOT/f'certificates-{args.label}.jsonl'
    with path.open('w') as fp:
        for r in out:fp.write(json.dumps(r,separators=(',',':'))+'\n')
    print(dict(counts))
if __name__=='__main__':main()
