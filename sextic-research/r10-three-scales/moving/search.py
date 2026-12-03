"""Move the cube-gap scale independently of both coefficient-pair scales."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from collections import Counter
import json,sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from fibres import inputs, primes
from linked import locate

def add(P,Q):
    if not P:return Q
    if not Q:return P
    x,y=P;u,v=Q
    if x==u and y==-v:return None
    m=3*x*x/(2*y) if P==Q else (v-y)/(u-x)
    a=m*m-x-u
    return a,m*(x-a)-y

def positive_gap(P,t):
    x,y=P
    if not x:return None
    z=(y+36*t)/(6*x);w=(y-36*t)/(6*x)
    assert z**3-w**3==t
    if not z or not w:return None
    if abs(z)<abs(w):z,w=-w,-z
    n=lcm(z.denominator,w.denominator)
    zz,ww=int(z*n),int(w*n)
    return zz,ww,n

def run(ns):
    cache={}
    records=[];hist=Counter()
    pp=primes(397)
    for index,side,e,f,sign,cc,dd,c,d,t in inputs():
        p=(F(12*t,f-sign*e),F(36*t*(f+sign*e),f-sign*e))
        key=(index,side,e,f,sign)
        point=p
        for mult in range(2,max(ns)+1):
            point=add(point,p)
            if mult not in ns:continue
            gap=positive_gap(point,t)
            if not gap:
                hist['degenerate']+=1;continue
            z,w,n=gap; rhs=z**6-w**6
            assert rhs>0
            for prime in pp:
                if not locate((c,d,-rhs),prime):
                    hist['local']+=1
                    break
            else:
                hist['passed']+=1
                records.append([*key,mult,z,w,n])
    tag='-'.join(map(str,ns))
    (ROOT/f'eligible-{tag}.json').write_text(json.dumps(records,separators=(',',':'))+'\n')
    (ROOT/f'summary-{tag}.json').write_text(json.dumps(hist,sort_keys=True)+'\n')
    print('multiples',ns,hist,flush=True)
if __name__=='__main__':run([int(i) for i in sys.argv[1:]] or [2,3,4])
