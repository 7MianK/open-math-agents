"""Verify the paired descent and the three-point collinearity for the balanced seeds."""
from fractions import Fraction
from itertools import combinations_with_replacement
import argparse
import json
import subprocess
from pathlib import Path
import sys

H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent))
from scan import inputs
from sieve import GP, models, generate, check_polynomials, run, value
from verify import finite,group
from check_deep import quartic_identity
from ramified import prime
from sympy import symbols,expand,cancel


def line_identity():
    t,u,Z,K=symbols('t u Z K')
    xs=(t,u,-t-u); e3=xs[0]*xs[1]*xs[2]
    for i in range(3):
        xi=xs[i]; c=xs[(i+1)%3]-xs[(i+2)%3]
        X=K*c*c/xi**2
        Y=-8*K*K*Z**3/xi**3
        assert cancel(Y*e3-2*K*Z**3*(X-K))==0


def planted():
    n=2**6+3**6+5**6
    r=run(1,1,n,100)
    # c=-1,h=5,z=1 gives the three signed bases 4,6,-10.
    xi=[4,6,-10];k=32*n
    candidates=[set(range(1<<len(r['curves'][0]['covers']))) for _ in xi]
    for p in [5,7,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71]:
        form=r['curves'][0]['model']; aa,bb,cc=form
        if p<=3 or (aa*aa*bb*bb-4*bb**3-4*aa**3*cc-27*cc*cc+18*aa*bb*cc)%p==0:continue
        hints=[]
        for Q,A,B in r['curves'][0]['covers']:
            for t in range(p):
                ys=[v for v in range(1,p) if (v*v-value(Q,t,p))%p==0]
                if ys:hints.append([t,ys[0]]);break
            else:break
        if len(hints)!=len(r['curves'][0]['covers']):continue
        points,cosets=group(form,p,r['curves'][0]['covers'],hints)
        for i in range(3):
            x=xi[i];c=xi[(i+1)%3]-xi[(i+2)%3]
            if x%p==0:P=None
            else:P=k*c*c*pow(x,-2,p)%p,-8*k*k*pow(x,-3,p)%p
            assert P in points
            candidates[i].intersection_update(j for j,ss in enumerate(cosets) if P in ss)
    triples=[(a,b,c) for a in candidates[0] for b in candidates[1] for c in candidates[2] if a^b^c==0]
    assert triples
    return dict(N=n,actual_direct_labels=[sorted(v) for v in candidates],zero_sum_triples=triples)


def verify(recompute=False):
    line_identity()
    rows=inputs(); assert len(rows)==28
    result=[];primes=set()
    for A,B,n,fac in rows:
        row=json.loads((H/f'{A}-{B}.json').read_text())
        assert (row['A'],row['B'],row['N'],row['a'],row['b'])==(A,B,n,1,1)
        assert any(p not in (2,3,11) and e%6 for p,e in fac)
        for cv,m in zip(row['curves'],models(1,1,n),strict=True):
            assert cv['fields']==[[-1188,1]]
            check_polynomials(m,cv['covers'])
            if recompute:
                new=generate(m,True)
                assert new==cv
        quartic_identity(row)
        rem={(i,j) for i in range(1<<len(row['curves'][0]['covers'])) for j in range(1<<len(row['curves'][1]['covers']))}
        for rec in row['used']:
            primes.add(rec['p']);z=finite(row,rec)
            rem.intersection_update(map(tuple,z['allowed']))
            assert sorted(rem)==list(map(tuple,rec['remaining']))
        assert sorted(rem)==list(map(tuple,row['remaining']))
        for rec in row['ramified']:
            primes.add(rec['p']);z=prime(row,rec['p'])
            assert json.loads(json.dumps(z))==rec
            rem.intersection_update(map(tuple,z['allowed']))
        assert sorted(rem)==list(map(tuple,row['remaining_ramified']))
        labels=sorted({first for first,_ in rem})
        triples=[t for t in combinations_with_replacement(labels,3) if t[0]^t[1]^t[2]==0]
        mode='finite Kummer'
        if rem and not triples:mode='three-point Kummer'
        elif rem:
            assert (A,B)==(49294931,112580928) and 0 not in labels
            m=row['curves'][0]['model'];u,v,w=m
            gp=f'E=ellinit([0,{u},0,{v},{w}]);T=ellrankinit(E);print([bnfcertify(T[3][1]),ellrank(T),elltors(E)[1]]);\n'
            g=subprocess.run([GP,'-fq','-s','192M'],input=gp,text=True,capture_output=True)
            assert not g.stderr and json.loads(g.stdout)==[1,[1,1,2,[]],1]
            mode='three-point Kummer and rank one'
        result.append(dict(A=A,B=B,N=n,remaining=sorted(rem),direct_triples=triples,reason=mode))
    ps=sorted(primes)
    gp=subprocess.run([GP,'-fq'],input=f'print(vector({len(ps)},i,isprime({ps}[i])));\n',text=True,capture_output=True)
    assert not gp.stderr and json.loads(gp.stdout)==[1]*len(ps)
    control=planted()
    report=dict(excluded=28,reasons={m:sum(z['reason']==m for z in result) for m in sorted({z['reason'] for z in result})},finite_primes=len(ps),control=control,rows=result)
    (H/'audit.json').write_text(json.dumps(report,separators=(',',':'))+'\n')
    print(report['reasons'],control)
if __name__=='__main__':
    args=argparse.ArgumentParser();args.add_argument('--recompute',action='store_true')
    verify(args.parse_args().recompute)
