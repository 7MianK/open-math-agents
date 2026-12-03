"""Independently replay quadratic classes and obstructions using primitive source directions."""
import json,sys,subprocess
from functools import cache
from pathlib import Path
from math import gcd,prod
from sieve import test
from seeds import signed_targets,finite_tests

@cache
def cubic_image(m):
    return {((x*x*x-195*x*y*y)%m,(3*x*x*y-65*y*y*y)%m) for x in range(m) for y in range(m)}

@cache
def source(n,p,e):
    m=p**e
    sixth={pow(x,6,m) for x in range(m)}
    rows=[(x,1) for x in range(m)]+[(1,y) for y in range(0,m,p)]
    inv=pow(n,-1,m)
    return [(pow(x,3,m),pow(y,3,m)) for x,y in rows if ((pow(x,6,m)+65*pow(y,6,m))*inv)%m in sixth]

def local(n,a,b,p,e):
    m=p**e
    inv=pow(a*a+65*b*b,-1,m)
    A,B=a*inv%m,-b*inv%m
    image=cubic_image(m)
    return any(((A*x-65*B*y)%m,(A*y+B*x)%m) in image for x,y in source(n%m,p,e))

def direction(fac,a,b,n):
    assert a*a+65*b*b==n**4
    out=[]
    for p,e in fac:
        if 260%p:
            assert gcd(a*b,p)==1
            w=-a*pow(b,-1,p)%p
            assert (w*w+65)%p==0
            out.append(w>p-w)
    return tuple(out)

def main(height,gp):
    seeds=[json.loads(s) for s in Path(f'bad-support-{height}.jsonl').read_text().splitlines()]
    classes=dict(json.loads(s) for s in Path(f'classes-{height}.jsonl').read_text().splitlines())
    live=set()
    labels=auxiliary=0
    for f,A,D,n,fac in seeds:
        assert gcd(f,A)==1 and D==f**6-65*A**6 and n==prod(p**k for p,k in fac)
        w,e=integer_root(D//n,6)
        assert e and D==n*w**6
        rows=classes[n]
        dirs={direction(fac,a,b,n) for i,a,b in rows}
        assert len(rows)==len(dirs)==2**sum(260%p!=0 for p,e in fac)
        for i,a,b in rows:
            labels+=1
            fail=test(n,fac,a,b)
            if not fail:live.add(n);continue
            mode,p,*depth=fail
            if mode=='support':
                # In the surviving split branch alpha and gamma differ by a cube.
                assert (a*a+65*b*b)%p==0
                assert p%3==1 and any(pow(c%p,(p-1)//3,p)!=1 for c in (a,b))
            else:
                assert not local(n,a,b,p,depth[0]),(n,i,fail)
                auxiliary+=1
    assert live=={json.loads(s)[3] for s in Path(f'live-{height}.jsonl').read_text().splitlines()}
    print('Verified complete orientation sets, individual source-chart obstructions and remaining targets:',len(classes),labels,auxiliary,len(live))
    controls(gp)

from sympy import integer_nthroot as integer_root

def controls(gp):
    for u,v,t in [(67,562,11),(3165,107,11),(2964,1579,11),(2897,2141,11)]:
        n,rem=divmod(u**6+65*v**6,t**6)
        assert rem==0 and all(n%m in vals for m,vals in finite_tests())
        row,=signed_targets([(0,0,n)],gp)
        assert row[3]==n
        fac=row[4]
        expr=Path('classes.gp').read_text()+f'classes({n},{fac});\n'
        r=subprocess.run([gp,'-fq'],input=expr,text=True,capture_output=True,check=True)
        assert not r.stderr
        _,rows=json.loads(r.stdout)
        pr=[p for p,e in fac if 260%p]
        match=[(i,a,b) for i,a,b in rows if all((a*v**3-b*u**3)%p==0 for p in pr)]
        assert len(match)==1
        i,a,b=match[0]
        assert test(n,fac,a,b) is None
        print('Recovered planted orientation for (u,v,t,N):',u,v,t,n,i)

if __name__=='__main__':main(*sys.argv[1:])
