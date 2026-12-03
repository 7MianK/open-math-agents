#!/usr/bin/env python3
"""Integral Fermat-six Picard and transcendental lattices in paired character coordinates."""
from itertools import product
from fractions import Fraction
from pathlib import Path
from subprocess import run
from shutil import which
from collections import Counter
from math import gcd
import argparse,json

HERE=Path(__file__).resolve().parent
ONE=(1,0)
ZERO=(0,0)
def add(x,y): return x[0]+y[0],x[1]+y[1]
def mul(x,y):
    a,b=x; c,d=y
    return a*c-b*d,a*d+b*c+b*d
def conj(x): return x[0]+x[1],-x[1]
def neg(x): return -x[0],-x[1]
def inverse(x):
    a,b=conj(x); norm=mul(x,(a,b))[0]
    return Fraction(a,norm),Fraction(b,norm)
def scale(n,x): return n*x[0],n*x[1]

U=[ONE]
for _ in range(5):U.append(mul(U[-1],(0,1)))

def characters():
    for k in product(range(1,6),repeat=4):
        if sum(k)%6: continue
        neg=tuple(6-j for j in k)
        if k<=neg:yield k

def is_trans(k):
    return sum(k) != 12

def coordinates(k,val):
    if k==(3,3,3,3):
        assert not val[1]
        return [val[0]]
    return list(val)

def eval_generators(chars):
    rows=[[] for k in chars for _ in coordinates(k,ONE)]
    for exp in product(range(6),repeat=3):
        column=[a for k in chars for a in coordinates(k,U[sum(j*t for j,t in zip(exp,k[1:]))%6])]
        for row,a in zip(rows,column):row.append(a)
    return rows

def line_c(k):
    if (k[0]+k[1])%6: return ZERO
    den = mul(add(ONE,neg(U[k[0]])),add(ONE,neg(U[k[2]])))
    a,b=scale(36,inverse(den))
    assert a.denominator==b.denominator==1
    return int(a),int(b)

def frob(k,p):
    g=next(g for g in range(2,p) if len({pow(g,j,p) for j in range(p-1)})==p-1)
    logs={pow(g,j,p):j%6 for j in range(p-1)}
    s=ZERO
    for x in range(1,p):
        for y in range(1,p):
            z=(1-x-y)%p
            if z:
                e=k[1]*logs[x]+k[2]*logs[y]+k[3]*logs[z]+k[0]*logs[p-1]
                s=add(s,U[e%6])
    return scale(Fraction(1,p),s)

def gpval(v):
    if isinstance(v, list):return '['+','.join(map(gpval,v))+']'
    return str(v)
def gpmat(rows):
    return '['+';'.join(','.join(map(gpval,r)) for r in rows)+']'
def diagonal_action(chars,op):
    size=sum(len(coordinates(k,ONE)) for k in chars)
    rows=[[0]*size for _ in range(size)]
    i=0
    for k in chars:
        dim=len(coordinates(k,ONE))
        for j in range(dim):
            v=(ONE,(0,1))[j]
            w=op(k,v)
            for l,c in enumerate(coordinates(k,w)):rows[i+l][i+j]=c
        i+=dim
    return rows
def run_lattices(gp,p):
    cs=list(characters())
    ac=[k for k in cs if not is_trans(k)]
    tc=[k for k in cs if is_trans(k)]
    a,t=eval_generators(ac),eval_generators(tc)
    c=[v for k in ac for v in coordinates(k,line_c(k))]
    assert all(line_c(k)==ZERO for k in tc)
    assert len(a)==85 and len(t)==20
    ops=dict(D=lambda k,x:mul(U[k[3]],x),C=lambda k,x:conj(x),
             F=lambda k,x:mul(frob(k,p),x))
    text=[f'A={gpmat(a)};',f'T={gpmat(t)};',
          f'lc={gpval(c)}~;',
          'AP=mathnf(A*matkerint(T)); TP=mathnf(T*matkerint(A));',
          'if(matsize(AP)!=[85,85] || matsize(TP)!=[20,20],error("ranks"));',
          'P=matconcat([1,matrix(1,85);-lc,6*AP]);',
          'print("ranks ",matrank(P)," ",matrank(TP));']
    for label,op in ops.items():
        B=diagonal_action(ac,op)
        U0=diagonal_action(tc,op)
        text+= [f'B={gpmat(B)}; L{label}=P^-1*matconcat([1,matrix(1,85);matrix(85,1),B])*P;',
                f'if(denominator(L{label})!=1,error("nonintegral Picard {label}"));',
                f'B={gpmat(U0)}; W{label}=TP^-1*B*TP;',
                f'if({p}%denominator(W{label})!=0,error("transcendental denominator"));']
    text.extend(['I86=matid(86); I20=matid(20);',
          'if(LD^6!=I86 || LC^2!=I86 || LF^6!=I86,error("incorrect order"));',
          'if(LC*LD*LC!=LD^-1 || LD*LF!=LF*LD,error("incorrect relation"));',
          'V=matconcat([LD-I86;LC-I86;LF-I86]);',
          'sv=matsnf(V~); print("Picard invariant rank ",#select(x->x==0,sv));',
          'print("Picard H1 orders ",select(x->x>1,sv));',
          'v=matconcat([WD-I20,WC-I20]); print("T coinvariants by inertia and conjugation ",select(x->x!=1,matsnf(v)));',
          f'v=matconcat([v,{p}*(WF-I20)]); print("T coinvariants incl denominator-cleared Frobenius ",select(x->x!=1,matsnf(v)));',
          'print("inertia characteristic polynomial ",factor(charpoly(WD)));',
          'print("complete");'])
    result=run([gp,'-q','-f','-s','256M'],input='\n'.join(text)+'\n',text=True,capture_output=True)
    if result.stderr or 'complete' not in result.stdout:
        print(result.stderr); print(result.stdout); raise RuntimeError('PARI verification failed')
    return result.stdout

def inputs():
    rows=[json.loads(line) for line in (HERE.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
    counts=Counter(len([p for p,e in zip(ps,es) if p>3 and gcd(e,6)==1]) for n,ps,es in rows)
    assert len(rows)==437 and min(counts)>=2
    return counts

if __name__=='__main__':
    parse=argparse.ArgumentParser(description=__doc__)
    parse.add_argument('--gp',default=which('gp') or '/tmp/sextic-pari/usr/bin/gp')
    parse.add_argument('--p',type=int,default=7,choices=[7,19])
    args=parse.parse_args()
    out=run_lattices(args.gp,args.p)
    print('ramification places per row',dict(sorted(inputs().items())))
    print(out,end='')
    (HERE/f'lattice-{args.p}.txt').write_text(out)
