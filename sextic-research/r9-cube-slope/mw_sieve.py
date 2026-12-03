"""Mordell-Weil residue sieve at good, seed-unramified primes, using the complete bases."""
import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path
from sympy import primerange
from run import source

ROOT=Path(__file__).parent

def on_field(P,p):
    vals=[F(*ab) for ab in P]
    if any(a.denominator%p==0 for a in vals):return None
    return tuple((a.numerator*pow(a.denominator,-1,p))%p for a in vals)

def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    if x==u:m=3*x*x*pow(2*y,-1,p)
    else:m=(v-y)*pow(u-x,-1,p)
    a=(m*m-x-u)%p
    return a,(m*(x-a)-y)%p

def orbit(d,P,p,B):
    R=on_field(P,p)
    def multiple(n):
        a=None;v=R
        while n:
            if n%2:a=add(a,v,p)
            v=add(v,v,p);n//=2
        return a
    if multiple(B) is not None:return []
    cyc=[];q=None
    while not cyc or q is not None:
        if q is None: ab=(2,0)
        else:
            u,v=q
            ab=((pow(36*d+v,6,p)+pow(36*d-v,6,p))%p,pow(6*u,6,p))
        cyc.append(ab);q=add(q,R,p)
    assert B%len(cyc)==0
    return cyc

def field_masks(p,seeds):
    g=math.gcd(p-1,6);e=(p-1)//g
    values={pow(x,e,p) for x in range(1,p)}
    ramified=sum(1<<i for i,N in enumerate(seeds) if N%p==0)
    masks={x:ramified for x in values}
    for i,N in enumerate(seeds):
        if N%p:
            masks[pow(N,e,p)]|=1<<i
    full=(1<<len(seeds))-1
    return [full if x==0 else masks[pow(x,e,p)] for x in range(p)]

def screen(Qs,ss,B,mask,nseeds):
    full=(1<<nseeds)-1;out=[]
    for i,j in ss:
        seq=[full]*B;used=[]
        for p,orb in Qs:
            if i*j%p==0:continue
            vals=mask[p];u=pow(i,6,p);v=pow(j,6,p)
            cycle=[vals[(u*a+v*b)%p] for a,b in orb]
            seq=[a&b for a,b in zip(seq,cycle*(B//len(cycle)))]
            used.append(p)
            if not any(seq):break
        survive=0
        for a in seq:survive|=a
        out.append(dict(scale=[i,j],primes=used,surviving_mask=hex(survive),survive=survive.bit_count()))
    return out

def do(jobs,seeds,B,pmax):
    ps=list(primerange(5,pmax+1));mask={}
    curves=[]
    for j in jobs:
        if j['tag']!='catalogue' or j['rank']!=1 or j['tors']:continue
        d=j['d'];P=j['points'][0]
        fields=[]
        for p in ps:
            if d%p==0:continue
            orb=orbit(d,P,p,B)
            if not orb:continue
            fields.append((p,orb))
            if p not in mask:mask[p]=field_masks(p,seeds)
        rows=screen(fields,j['scales'],B,mask,len(seeds))
        curves.append(dict(d=d,label=j['name'],group_period_divisor=B,scales=rows))
        print(j['name'],len(fields),sum(r['survive'] for r in rows),flush=True)
    return dict(B=B,pmax=pmax,curves=curves)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--period',type=int,default=5040)
    ap.add_argument('--pmax',type=int,default=1500);ap.add_argument('--out',default='mw-results.json')
    args=ap.parse_args();jobs=json.loads((ROOT/'jobs.json').read_text())
    rows=do(jobs,[n for n,c in source()],args.period,args.pmax)
    (ROOT/args.out).write_text(json.dumps(rows,separators=(',',':'))+'\n')
