"""Independent point-count Fourier and full integral cohomology-lattice audit."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from pathlib import Path
from subprocess import run
import argparse

# a+bω, ω²+ω+1=0, ζ6=1+ω.
Z=((1,0),(1,1),(0,1),(-1,0),(-1,-1),(0,-1))
def times(v,w):
    a,b=v;c,d=w;return a*c-b*d,a*d+b*c-b*d
def bar(v):return v[0]-v[1],-v[1]
def norm(v):return times(v,bar(v))[0]
def coords(k,v):return [v[0]] if k==(3,3,3,3) else list(v)
def trace_eigenvalues(p):
    g=next(j for j in range(2,p) if len({pow(j,i,p) for i in range(p-1)})==p-1)
    def dist(t):return Counter(pow(g,t,p)*pow(i,6,p)%p for i in range(p))
    def conv(a,b):
        c=Counter()
        for i,na in a.items():
            for j,nb in b.items():c[(i+j)%p]+=na*nb
        return c
    vals={}
    for a,b,c in product(range(6),repeat=3):
        n=(conv(conv(dist(0),dist(a)),conv(dist(b),dist(c)))[0]-1)//(p-1)
        vals[a,b,c]=n-(1+p+p*p)
    def fourier(k):
        a=b=0
        for exp,tr in vals.items():
            v,w=Z[sum(i*j for i,j in zip(k[1:],exp))%6];a+=tr*v;b+=tr*w
        return Q(a,216*p),Q(b,216*p)
    return fourier

def mat(rows):return '['+';'.join(','.join(map(str,r)) for r in rows)+']'
def line(k):
    if (k[0]+k[1])%6:return (0,0)
    a,b=Z[k[0]];c,d=Z[k[2]];den=times((1-a,-b),(1-c,-d));v,w=bar(den);n=norm(den);assert (36*v)%n==(36*w)%n==0
    return 36*v//n,36*w//n

def audit(p,gp):
    cs=[k for k in product(range(1,6),repeat=4) if sum(k)%6==0 and k<=tuple(6-j for j in k)]
    ac=[k for k in cs if sum(k)==12];tc=[k for k in cs if sum(k)!=12];cs=ac+tc
    cols=[[1]+[j for k in cs for j in coords(k,tuple(-v for v in line(k)))]]
    for e in product(range(6),repeat=3):
        cols.append([0]+[6*j for k in cs for j in coords(k,Z[sum(i*j for i,j in zip(k[1:],e))%6])]);
    D=len(cols[0]);assert D==106
    rows=list(zip(*cols));mats=[[[0]*D for _ in range(D)] for _ in range(4)];G,ROT,CC,FR=mats
    G[0][0]=Q(1,6);ROT[0][0]=CC[0][0]=FR[0][0]=1
    ff=trace_eigenvalues(p);i=1
    for k in cs:
        m=len(coords(k,(1,0)));weight=(-1,0)
        for k_i in k:
            v,w=Z[k_i];weight=times(weight,(1-v,-w))
        assert weight[1]==0
        wt=Q(weight[0],216*36)
        if m==1:G[i][i]=wt
        else:G[i][i]=G[i+1][i+1]=2*wt;G[i][i+1]=G[i+1][i]=-wt
        F=ff(k);assert norm(F)==1
        for j,v in enumerate([(1,0),(0,1)][:m]):
            for A,el in zip([ROT,CC,FR],[times(v,Z[k[3]]),bar(v),times(v,F)]):
                for l,c in enumerate(coords(k,el)):A[i+l][i+j]=c
        i+=m
    src=f'''H=mathnf({mat(rows)});G={mat(G)};R={mat(ROT)};C={mat(CC)};F={mat(FR)};
M=H*matkerint(vecextract(H,"87..106","1..106"));T=H*matkerint(vecextract(H,"1..86","1..106"));
check(M,d)=if(denominator(M)!=1||matdet(M)!=d,error("intersection"));
disc=2^40*3^30;check(H~*G*H,-1);check(M~*G*M,-disc);check(T~*G*T,disc);
print("intersection determinants ",[matdet(H~*G*H),matdet(M~*G*M),matdet(T~*G*T)]);
Id=matid(86);J=matid(20);
U=vecextract(M,"1..86","1..86");V=vecextract(T,"87..106","1..20");
alg(g)=U^-1*vecextract(g,"1..86","1..86")*U;
tra(g)=V^-1*vecextract(g,"87..106","87..106")*V;
A=alg(R);B=alg(C);S=alg(F);if(denominator(matconcat([A,B,S]))!=1,error("noninteger Picard action"));
H1=matsnf(matconcat([A-Id;B-Id;S-Id])~);print("Picard index factors and invariants ",select(n->n!=1,H1));
A=tra(R);B=tra(C);S=tra(F);v=matconcat([A-J,B-J]);if(denominator(v)!=1||denominator({p}*(S-J))!=1,error("trans denominators"));
print("rotation/conjugation factors ",select(n->n!=1,matsnf(v)));print("with point-count Frobenius ",select(n->n!=1,matsnf(matconcat([v,{p}*(S-J)]))));print("OK");
'''
    r=run([gp,'-fq','-s','300M'],input=src,text=True,capture_output=True,check=True);assert not r.stderr,r.stderr;assert 'OK' in r.stdout;print('p =',p,'\n'+r.stdout)
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--gp',default='/tmp/sextic-pari/usr/bin/gp');parser.add_argument('primes',nargs='*',type=int,default=[7,19]);args=parser.parse_args()
    for p in args.primes:audit(p,args.gp)
