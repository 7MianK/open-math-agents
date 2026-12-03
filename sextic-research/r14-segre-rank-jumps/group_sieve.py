"""Finite simultaneous Mordell-Weil sieve with exact good-reduction square-locus images."""
import json,argparse
from math import gcd,isqrt
from sympy import primerange
from seeds import ROOT
def plus(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;z,w=Q
    if x==z:
        if (y+w)%p==0:return None
        m=3*x*x*pow(2*y,-1,p)%p
    else:m=(w-y)*pow(z-x,-1,p)%p
    a=(m*m-x-z)%p;return a,(m*(x-a)-y)%p
def times(n,P,p):
    R=None
    while n:
        if n&1:R=plus(R,P,p)
        P=plus(P,P,p);n//=2
    return R
def powers(P,n,p):
    out=[];R=None
    for j in range(n):out.append(R);R=plus(R,P,p)
    return out
def reduce(P,p):
    if P[0][1]%p==0:return None
    return tuple(n*pow(d,-1,p)%p for n,d in P)
def images(p,k,c,S,T):
    l={};pow6=[pow(i,6,p) for i in range(p)]
    for x,h in enumerate(pow6):l.setdefault(h,[]).append(x)
    out=set()
    # X^6 + S W^6 = T Z^6. In the affine chart Z=1, X/(Z) gives
    # the sixth-root variable. Its square is the old cubic coordinate F^2 U.
    for w,w6 in enumerate(pow6):
        for x in l.get((T-S*w6)%p,[]):
            if x==0:out.add(None)
            else:out.add((4*k*c*w*w*pow(x,-4,p)%p,4*k*(T+S*w6)*pow(x,-6,p)%p))
    # At infinity W is nonzero and (X/W)^6=-S. The image is (0,-4k).
    if (-S)%p in l:out.add((0,-4*k%p))
    assert all(P is None or (P[1]**2-P[0]**3-16*k*k)%p==0 for P in out)
    return out
def run(M,pto,idx,path):
    data=json.loads((ROOT/'screened.json').read_text())[idx];k,A,B,F,S,T,c,_=data
    cert=json.loads((ROOT/'viable-jumps.json').read_text())[str(idx)]['data']
    P,Q=cert['marked'],cert['additional']
    assert M%3==0 and idx==47
    # All allowable rational combinations have this unique global Kummer coset.
    alive=[(i,j) for i in range(1,M,3) for j in range(0,M,3)]
    traces=[]
    for p in primerange(5,pto+1):
        if (k*S*T*F)%p==0:continue
        B0=16*k*k%p
        squares=[0]*p
        for y in range(p):squares[y*y%p]+=1
        order=1+sum(squares[(x**3+B0)%p] for x in range(p))
        m=gcd(order,M)
        if m==1:continue
        mult=order//m
        Pp,Qp=[times(mult,reduce(t,p),p) for t in [P,Q]]
        if Pp is None and Qp is None:continue
        imageset={times(mult,Y,p) for Y in images(p,k,c,S,T)}
        rs={(i%m,j%m) for i,j in alive};ps=powers(Pp,m,p);qs=powers(Qp,m,p)
        ok={(i,j) for i,j in rs if plus(ps[i],qs[j],p) in imageset}
        new=[(i,j) for i,j in alive if (i%m,j%m) in ok]
        if len(new)<len(alive):
            traces.append([int(p),order,m,len(imageset),len(new)])
            print(p,m,len(new),flush=True)
        alive=new
        if not alive:break
    out=dict(seed=[A,B,F],M=M,pto=pto,starting=(M//3)**2,final=len(alive),trace=traces)
    if len(alive)<=500:out['surviving']=alive
    path.write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('M',type=int);ap.add_argument('pto',type=int);args=ap.parse_args()
    run(args.M,args.pto,47,ROOT/f'group-sieve-{args.M}.json')
