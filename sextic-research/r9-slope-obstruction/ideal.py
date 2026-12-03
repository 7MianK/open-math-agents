"""Sixth-power ideal-class obstruction in Q(sqrt(-C)) for locally viable fibres."""
import argparse
import collections
import itertools
import json
import math
import shutil
import subprocess
from local import HERE,INPUT,small_factors,strip

def sf(n):
    return math.prod(p for p in small_factors(n) if strip(n,p)[0]%2)

def main(H,gp):
    seeds=[json.loads(row) for row in INPUT.read_text().splitlines()]
    rows=[json.loads(line) for line in (HERE/f'local-{H}.jsonl').read_text().splitlines()]
    todo=collections.defaultdict(set)
    for idx,a,b in rows:
        N,pr,ex=seeds[idx]
        C=a*a+2*b*b
        todo[sf(C)].update({2,*pr,*small_factors(b*C)})
    source=['default(parisizemax,"512M");','default(parisize,"32M");']
    for D,ps in sorted(todo.items()):
        source.append(f'K=bnfinit(x^2+{D}); if(bnfcertify(K)!=1,error("bad BNF")); G=K.cyc; print([{D},0,G]);')
        source.append(f'P={sorted(ps)};')
        source.append(f'if(sum(i=1,#G,gcd(6,G[i])-1), for(i=1,#P,p=P[i]; f=idealprimedec(K,p)[1]; print([{D},p,f.e,f.f,Vec(bnfisprincipal(K,f,0))])));')
    source.append('quit')
    raw=subprocess.run([gp,'-fq'],input='\n'.join(source),text=True,capture_output=True,check=True)
    assert '***' not in raw.stderr.replace('  ***   Warning: new maximum stack size = 512000000 (488.281 Mbytes).','').replace('  ***   Warning: new stack size = 32000000 (30.518 Mbytes).',''),raw.stderr
    data={};groups={}
    for line in raw.stdout.strip().splitlines():
        D,p,*v=json.loads(line)
        if not p:
            groups[D]=v[0]
        else:
            data[D,p]=v
    assert set(groups)==set(todo)
    print('Certified quadratic class groups',len(groups))
    excluded=[]
    for idx,a,b in rows:
        N,pr,_=seeds[idx]
        C=a*a+2*b*b
        L=2*N*b*b
        D=sf(C)
        mods=tuple(math.gcd(m,6) for m in groups[D])
        if math.prod(mods)==1:
            continue
        zero=(0,)*len(mods)
        states={zero}
        for p in {2,*pr,*small_factors(b*C)}:
            e,f,coordinates=data[D,p]
            nu=strip(L,p)[0]
            if f==2:
                continue
            if e==2:
                choices=[nu]
            else:
                cvaluation=strip(C,p)[0]
                assert cvaluation%2==0
                gap=2*(p==2)+cvaluation
                choices=[nu-gap,gap-nu]
                if nu%2==0:
                    choices.append(0)
            states={tuple((c+u*r)%m for c,r,m in zip(s,coordinates,mods)) for s in states for u in choices}
        if zero not in states:
            excluded.append((idx,a,b))
    (HERE/f'class-excluded-{H}.jsonl').write_text(''.join(json.dumps(row)+'\n' for row in excluded))
    print('Locally soluble rows',len(rows),'class-excluded',len(excluded),'remaining',len(rows)-len(excluded))
    print('Excluded first seed',[(a,b) for idx,a,b in excluded if not idx])
    print('First ten class obstructions',excluded[:10])
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('H',type=int)
    parser.add_argument('--gp',default=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp')
    args=parser.parse_args()
    main(args.H,args.gp)
