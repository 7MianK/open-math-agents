"""Extract every Fermat cubic twist from the first Cremona allgens file."""
import argparse
import hashlib
import json
import math
from fractions import Fraction as F
from pathlib import Path
from sympy import factorint

ROOT=Path(__file__).parent

def twist(t):
    a,b=t.numerator,t.denominator
    n=a*b*b
    root=math.prod(int(p)**(v//3) for p,v in factorint(n).items())
    return n//root**3,F(root,b)

def encode(P):
    return [[x.numerator,x.denominator] for x in P]

def extract(lines):
    curves=[]
    for line in lines:
        N,cl,num,ai,rank,tor,*points=line.split();a1,a2,a3,a4,a6=json.loads(ai)
        b2=a1*a1+4*a2;b4=a1*a3+2*a4;b6=a3*a3+4*a6
        if b2*b2!=24*b4:continue
        c6=-b2**3+36*b2*b4-216*b6
        if c6<=0 or math.isqrt(2*c6)**2!=2*c6:continue
        t=F(math.isqrt(2*c6),864)
        d,s=twist(t)
        assert t==d*s**3
        converted=[]
        for text in points:
            x,y,z=map(int,text.strip('[]').split(':'))
            x=F(x,z);y=F(y,z)
            assert y**2+a1*x*y+a3*y==x**3+a2*x*x+a4*x+a6
            u=(x+F(b2,12))/s**2;v=(y+F(a1*x+a3,2))/s**3
            assert v*v==u**3-432*d*d
            converted.append(encode((u,v)))
        rank=int(rank);tors=json.loads(tor)
        assert len(converted)==rank+len(tors)
        curves.append(dict(label=N+cl+num,d=d,rank=rank,tors=tors,points=converted,row=line))
    assert len({r['d'] for r in curves})==len(curves)
    return sorted(curves,key=lambda z:z['d'])

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('file',type=Path);args=a.parse_args()
    data=args.file.read_bytes();cs=extract(data.decode().splitlines())
    print(json.dumps(dict(sha256=hashlib.sha256(data).hexdigest(),curves=cs),indent=2))
