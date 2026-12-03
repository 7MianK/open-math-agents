"""Choose endpoints where a fixed primitive first shape divides the entire gap."""
from collections import Counter
from math import prod
import argparse,json
import numpy as np
from sympy import isprime
from free_second import ROOT, classify, control, eligible, factors, local_binary, recover_equal


def roots(sf):
    m=1;rr=[0]
    for p,n in sf.items():
        q=p**n
        units=[t for t in range(1,q) if pow(t,6,q)==1]
        inv=pow(m,-1,q)
        rr=[r+m*((t-r)*inv%q) for r in rr for t in units]
        m*=q
    return m,rr


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('high',type=int);ap.add_argument('u',type=int);ap.add_argument('v',type=int)
    args=ap.parse_args();H,u,v=args.high,args.u,args.v
    control();S=u**6+v**6;sf=factors(S);m,rr=roots(sf);assert m==S
    stats=Counter();cert=set(sf)
    # f must be prime to 42 (local Segre product) and S (S|gap and coprime f,e).
    V=np.arange(2,H+1,dtype=np.int64);V=V[np.gcd(V,42*S)==1];assert int(V[-1])*max(rr)<2**63
    path=ROOT/f'divisible-{u}-{v}-{H}.jsonl'; gap=ROOT/f'divisible-{u}-{v}-{H}.txt'
    with path.open('w',buffering=1) as out:
        for r in rr:
            residue=(V*r)%S
            for j in range(H//S+1):
                E=residue+j*S; valid=(E>0)&(E<V)&(np.gcd(E,V)==1)
                ff=V[valid];ee=E[valid];stats['candidate endpoints']+=len(ee)
                # Necessary valuation bounds at the small unit primes before huge powers are formed.
                for p,mod in ((2,32),(3,243)):
                    ok=(ee%p==0)|((ff+ee)%mod==0)|((ff-ee)%mod==0);ff=ff[ok];ee=ee[ok]
                # At 7 retain every coprime residue ratio; exact sixth-power test follows.
                for f,e in zip(ff,ee):
                    f,e=int(f),int(e);delta=f**6-e**6;assert delta%S==0
                    d=delta//S
                    if not eligible(d):stats['other finite-place failures']+=1;continue
                    fa=factors(f-e)+factors(f+e)+factors(f*f+f*e+e*e)+factors(f*f-f*e+e*e)
                    for p,n in sf.items():assert fa[p]>=n;fa[p]-=n
                    assert prod(p**n for p,n in fa.items())==d
                    cert.update(fa)
                    if any(p%4==3 and n%6 for p,n in fa.items()):stats['other inert factors']+=1;continue
                    fac=sorted((p,n%6) for p,n in fa.items() if n%6)
                    stats['everywhere locally soluble']+=1
                    status,branches=classify(fac);assert status!='local';stats[status]+=1
                    if status=='equal':recover_equal(f,e,u,v)
                    if status in ('equal','survives'):
                        N=prod(p**n for p,n in fac);sq=prod(p for p,n in fac if n%2)
                        out.write(json.dumps(dict(f=f,e=e,u=u,v=v,N=N,squarefree=sq,factors=fac,branches=branches,status=status))+'\n')
    assert all(p<2**64 and isprime(p) for p in cert)
    report=f'first=({u},{v}) S={S} CRT_roots={len(rr)} F<={H} '+json.dumps(dict(stats),sort_keys=True)
    print(report,flush=True);gap.write_text(report+'\n')


if __name__=='__main__':main()
