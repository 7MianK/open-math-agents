"""Check the factor obstructions, joined certificate sets, and positive cubic-descent controls."""
from pathlib import Path
from math import gcd,prod
from fractions import Fraction
from collections import Counter
import json,subprocess
from elements import DD,vb,classes,prepare,screen
from split import GP,H,ROOT,factor,rf

def gp(body):
    run=subprocess.run([GP,'-fq','-s','128M'],input=body,text=True,capture_output=True,check=True)
    assert not run.stderr,run.stderr
    return [json.loads(v) for v in run.stdout.splitlines()]

def controls():
    inputs=[(x,y) for x in range(1,7) for y in range(x,12) if gcd(x,y)==1]+[(1,132),(44615,1407194)]
    fs=factor([[H(x,y)] for x,y in inputs]);rows=[]
    for x,y in inputs:
        h=H(x,y);de=fs[h]
        g=prod(p**(e//6) for p,e in de.items());K=h//g**6
        f={p:e%6 for p,e in de.items() if e%6}
        rows.append((x,y,K,f,g))
    ps={p for x,y,n,f,g in rows for p in f if p>3 and p!=11}
    gens=prepare(ps);roots=rf(ps);log=[]
    for x,y,n,f,g in rows:
        z=screen(n,f,gens,roots);a,b=DD(x,y),vb(x,y)
        assert a*a+33*b*b==2*n*g**6
        prog='K=nfinit(Y^2+33);'+f'A=Mod(({a})+({b})*Y,Y^2+33);\n'
        for i in z['remaining']:
            u,v=z['reps'][i]
            prog+=f'B=Mod(({u})+({v})*Y,Y^2+33);print(#nfroots(K,x^3-A/B));\n'
        m=gp(prog)
        true=[i for i,k in zip(z['remaining'],m) if k]
        assert true,(x,y,n,z)
        log.append(dict(shape=[x,y],N=n,sixth_content=g,representatives=len(z['reps']),indices=z['remaining'],actual=true))
    return log

def rowset(path):
    return [json.loads(r) for r in path.read_text().splitlines()]

def coverage():
    raw=[];surv=[];el=[]
    good=0;bad=Counter()
    for label in ['free-100k','free-400k']:
        batch=[tuple(map(int,v.split())) for v in (ROOT/(label+'.txt')).read_text().splitlines()]
        shapes=rowset(ROOT/(label+'-s3.jsonl'))
        assert [(*r['Q'],r['R']) for r in shapes]==batch
        assert len(set(batch))==len(batch)
        for f,a,b,r in batch:
            assert gcd(gcd(f,a),b)==1 and min(a,b)>0 and f<=400000 and b%7==0 and a%7
            assert f**6-a**6-b**6==42**6*r
        for z in shapes:
            k,r=z['K'],z['R']
            from sympy import integer_nthroot
            q,rem=divmod(r,k)
            assert not rem and integer_nthroot(q,6)[1]
            if 'exclude' in z:
                p,e=z['exclude'];assert k%(p**e)==0 and k%(p**(e+1))!=0
                bad[p,e]+=1
            else:
                assert not z['hits']
                good+=1
        esc=[(tuple(r['Q']),r['K']) for r in shapes if 'exclude' not in r]
        els=rowset(ROOT/(label+'-elements.jsonl'))
        assert [(tuple(v['Q']),v['N']) for v in els]==esc
        el.extend(els);raw.extend(batch)
    checks='F=x^6+1+(x+1)^6;\n'
    for p,e in bad:
        checks+=f'p={p};print([isprime(p),poldegree(gcd(F*Mod(1,p),lift(Mod(x*Mod(1,p),F)^p)-x))]);\n'
    facts=gp(checks)
    for (p,e),(prime,deg) in zip(bad,facts):
        assert prime==1
        if deg:
            assert p<1000 and e>1
            assert all(H(t,1)%(p**e) for t in range(p**e))
    fs=factor([[z['N']] for z in el])
    allp=sorted({p for f in fs.values() for p in f})
    assert gp('P='+str(allp)+';print(vector(#P,i,isprime(P[i])));\n')==[[1]*len(allp)]
    for z in el:
        f=fs[z['N']]
        assert all(0<e<6 for e in f.values()) and prod(p**e for p,e in f.items())==z['N']
        if z['remaining']:surv.append((tuple(z['Q']),z['N']))
    dd=ROOT.parent/'r10-elliptic-selmer/free-balanced'
    extra={tuple(d['triple']):d for u in dd.glob('*.json') for d in [json.loads(u.read_text())]}
    assert set(extra)=={s for s,k in surv}
    for s,k in surv:
        j=extra[s]
        assert j['N']==k and not j['direct_zero_sum_triples'] and j['reason'] in ('finite Kummer','three-point Kummer')
        assert all(field[1]==1 for curve in j['curves'] for field in curve['fields'])
    return dict(wheel=len(raw),S3_excluded=sum(bad.values()),distinct_prime_power_certificates=len(bad),
                split=good,certified_element_primes=len(allp),elements_excluded=len(el)-len(surv),remaining=[[list(s),k,extra[s]['reason']] for s,k in surv])

if __name__=='__main__':
    z=dict(coverage=coverage(),positive_controls=controls())
    (ROOT/'audit.json').write_text(json.dumps(z,indent=2)+'\n')
    print('coverage',z['coverage'])
    print('positive controls',len(z['positive_controls']), 'last',z['positive_controls'][-1])
