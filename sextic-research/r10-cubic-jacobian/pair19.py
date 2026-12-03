from itertools import product
import json
from math import prod,isqrt
from pathlib import Path
from sympy import sqrt_mod
HERE=Path(__file__).resolve().parent
N=4290108527655447713747049;D=58771*6706181;B=-27*D*N*N;p=19

def vu(x):
    e=0
    while x%p==0:x//=p;e+=1
    return e,x%p

def sig(f,d,r,j):
    a,b,t,e=f
    prec=1+vu(a*a-d*b*b)[0];u=r;m=p
    for k in range(1,prec):u+=m*(-((u*u-d)//m)*pow(2*u,-1,p)%p);m*=p
    assert (u*u-d)%m==0
    v,s=vu((a+j*b*u)%m);w,q=vu(t);return (e*(v-w)%3,pow(s*pow(q,-1,p)%p,e*((p-1)//3),p))

def combine(A,B):return ((A[0]+B[0])%3,A[1]*B[1]%p)
def sim(fs,d,r,j):
    z=(0,1)
    for f in fs:z=combine(z,sig(f,d,r,j))
    return z

def neg(A):return -A[0]%3,pow(A[1],-1,p)
def powr(A,n):return (A[0]*n%3,pow(A[1],n,p))

def report():
    for d,cl,u,be,un in map(json.loads,(HERE/'classes.jsonl').read_text().splitlines()):
        b=B if d<0 else -27*B;h=isqrt(b//d);r=int(sqrt_mod(d,p));s=[]
        for j in (1,-1):s.append(sim(be,d,r,j))
        pair=combine(s[0],neg(s[1])),combine(s[1],neg(s[0]));ue=tuple(sim(un,d,r,j) for j in (1,-1));keep=[]
        vs={((0,1),(0,1))}
        H=h//19
        for sign in [1,-1]:
            J=0 if sign==1 else 1;w=pow(sign*2*H*r%p,(p-1)//3,p);lst=[None,None];lst[J]=(1,w);lst[1-J]=(2,pow(w,-1,p));vs.add(tuple(lst))
        for i in range(3):
            for j in (range(3) if un else [0]):
                x=tuple(combine(powr(c,i),powr(t,j)) for c,t in zip(pair,ue))
                if x in vs:keep.append((i,j))
        print('d',d,'root',r,'global',pair,'unit',ue,'local',sorted(vs),'survive',keep)
if __name__=='__main__':report()
