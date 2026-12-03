"""Construct progressions of integral slopes with locally soluble fibres at every place."""
import argparse,json,math,subprocess
from functools import lru_cache
from pathlib import Path
from sympy import primerange
HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'ternary-brauer-r8'/'factors.jsonl'
def load():
    return [json.loads(row) for row in SRC.read_text().splitlines()]
def prime_seeds(gp,ns):
    ps=sorted({p for n,pr,ex in ns for p,e in zip(pr,ex) if p>3 and e%6})
    program=(HERE/'ramified.gp').read_text()+''.join(f'pair({p})\n' for p in ps)
    job=subprocess.run([gp,'-fq'],input=program,text=True,capture_output=True,check=True)
    assert not job.stderr,job.stderr
    out={p:(x,y) for p,x,y in (json.loads(line) for line in job.stdout.splitlines())}
    assert set(ps)==set(out)
    return out

@lru_cache(maxsize=None)
def smooth_residues(p,n):
    sixths={pow(w,6,p) for w in range(1,p)}
    sixths={x*n%p for x in sixths}
    power=[pow(x,6,p) for x in range(p)]
    # Use a r-independent variable W if its derivative is nonzero, otherwise use X.
    selected={}
    if n and 2%p in sixths:
        return {s:('infty',) for s in range(p)}
    for s in range(p):
        for x in range(p):
            y=(s-x)%p
            rhs=(1+power[x]+power[y])%p
            if rhs in sixths or (not rhs and pow(x,5,p)!=pow(y,5,p)):
                selected[s]=(x,y)
                break
    return selected

def crt(t,m,s,q):
    return t+m*((s-t)*pow(m,-1,q)%q),m*q

def wild(n,p):
    # Choose a unit sixth-power coset for the right-hand side after the same
    # p^6 scaling on W throughout the entire fibre.
    e=0
    while n%p==0:
        n//=p;e+=1
    k=e%6
    mod=p**(k+3 if p==2 else k+2)
    n=n*p**k
    for s in range(mod):
        for x in range(mod):
            if (1+x**6+(s-x)**6-n)%mod==0:
                return mod,s,x
    raise RuntimeError((n,p))

def build(n,pr,exp,ram):
    t,m=0,1;constraints=[];universal=[]
    for p in (2,3):
        q,s,x=wild(n,p); t,m=crt(t,m,s,q); constraints.append(['wild',p,q,s,x])
    for p in sorted(set(pr)|set(primerange(5,401))):
        if p<5:continue
        e=exp[pr.index(p)] if p in pr else 0
        if e%6:
            x,y=ram[p]
            if x<0:raise ValueError(('no regular linear image',p))
            assert (x**6+y**6+1)%p==0 and (x**5-y**5)%p
            s=(x+y)%p
            constraints.append(['ram',p,p,s,x])
        elif p<=400:
            unit=n//p**e%p
            mask=smooth_residues(p,unit)
            if len(mask)==p:universal.append(p);continue
            assert mask,(p,n)
            s=min(mask)
            x,y=mask[s]
            constraints.append(['unit',p,p,s,x])
        else:continue
        t,m=crt(t,m,s,p)
    return dict(n=n,t=t,m=m,congruences=constraints,universal=universal)
if __name__=='__main__':
    args=argparse.ArgumentParser();args.add_argument('--gp',default='gp');args=args.parse_args()
    rows=load();ram=prime_seeds(args.gp,rows)
    (HERE/'ramified.jsonl').write_text(''.join(json.dumps([p,*xy])+'\n' for p,xy in sorted(ram.items())))
    out=[build(n,pr,es,ram) for n,pr,es in rows]
    (HERE/'progressions.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in out))
    print('Progressions',len(out),'largest modulus digits',max(len(str(r['m'])) for r in out))
    for i in (0,3):
        r=out[i];print(i,r['t'],r['m'],len(r['congruences']))
