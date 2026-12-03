"""Enumerate the complete positive triangle in each projective root lattice."""
from pathlib import Path
from math import gcd,prod
from functools import cache
import sys,json
from split_ap import ROOT,gp,H,lift

def reduced(m,r):
    v,w=(m,0),(r,1)
    dot=lambda a,b:a[0]*b[0]+a[1]*b[1]
    while True:
        if dot(w,w)<dot(v,v):v,w=w,v
        a,b=dot(v,w),dot(v,v)
        k=(2*a+b)//(2*b)
        if 2*abs(a)<=b:break
        w=(w[0]-k*v[0],w[1]-k*v[1])
    if v[0]*w[1]-v[1]*w[0]<0:w=(-w[0],-w[1])
    assert v[0]*w[1]-v[1]*w[0]==m
    return v,w
def slices(m,r,Z):
    (a,b),(c,e)=reduced(m,r)
    s=[0,a*Z,(a-b)*Z]
    for j in range(-(-min(s)//m),max(s)//m+1):
        lo,hi=-10**80,10**80
        # a*k+c*j>=1, (b-a)k+(e-c)j>=1, -b*k-e*j>=-Z.
        for u,t in ((a,1-c*j),(b-a,1-(e-c)*j),(-b,-Z+e*j)):
            if u>0:lo=max(lo,-(-t//u))
            elif u<0:hi=min(hi,t//u)
            elif t>0:hi=lo-1;break
        if lo<=hi:
            d,z=a*lo+c*j,b*lo+e*j
            D,T=a*hi+c*j,b*hi+e*j
            assert 0<d<z<=Z and 0<D<T<=Z
            yield (d,z,a if hi>lo else 0,b if hi>lo else 0,hi-lo+1)
def floor_sum(n,m,a,b):
    # Sum floor((a*i+b)/m), 0<=i<n; signed a,b first reduced to canonical residues.
    total=0
    while True:
        q,a=divmod(a,m);total+=q*n*(n-1)//2
        q,b=divmod(b,m);total+=q*n
        y=a*n+b
        if y<m:return total
        n,b=divmod(y,m);m,a=a,m
def triangle_count(m,r,Z):
    # Count d=rz (mod m), 1<=d<z, by summing the interval lengths over z directly.
    return floor_sum(Z,m,1-r,-r)-floor_sum(Z,m,-r,-r)
def controls():
    for m in range(2,17):
        for r in range(m):
            expected={(d,z) for z in range(2,101) for d in range(1,z) if (d-z*r)%m==0}
            got=[(d+i*a,z+i*b) for d,z,a,b,n in slices(m,r,100) for i in range(n)]
            assert len(got)==triangle_count(m,r,100)==len(expected) and set(got)==expected
def main(Z):
    controls()
    rows=json.loads((ROOT/'root-survivors.json').read_text())
    ns=sorted({s['N'] for s in rows})
    # Even N can have exponent 1 (z even, d odd), or zero in the other cases. Remove all 2.
    fs=gp(''.join(f'q=factorint({n});print([Vec(q[,1]~),Vec(q[,2]~)]);\n' for n in ns))
    fs={n:dict(zip(*f)) for n,f in zip(ns,fs)}
    ps=sorted({p for f in fs.values() for p in f if p>2})
    rr=gp('h=2*x^6+30*x^4+30*x^2+3;\n'+''.join(f'print(Vec(lift(polrootsmod(h,{p}))));\n' for p in ps))
    roots=dict(zip(ps,rr))
    @cache
    def sub(p,e):return lift(p,e,roots[p])
    with (ROOT/'lattice-lines.tmp').open('w') as o:
        for i,row in enumerate(rows):
            n=row['N']
            m=1;rs=[0]
            for p,e in fs[n].items():
                if p==2:continue
                q,ts=sub(p,e);iv=pow(m,-1,q)
                rs=[w+m*((t-w)*iv%q) for w in rs for t in ts];m*=q
            assert len(rs)==row['root_directions']
            o.write(f'N {i} {n}\n')
            for r in rs:
                count=0
                for line in slices(m,r,Z):
                    count+=line[-1];o.write('L '+' '.join(map(str,line))+'\n')
                assert count==triangle_count(m,r,Z)
        # Two genuine source points with denominator 43. Use certified partial divisors
        # of their residuals so the large-coordinate fixture also tests the interior of the triangle.
        for d,z,use in ((15473,6321405508,136728626826178525),
                        (6321378522,12642768557,1391246550944035)):
            assert H(d,z)%43**6==0 and gcd(d,z)==1
            n=H(d,z)//43**6
            assert n%use==0 and gcd(z,use)==1
            r=d*pow(z,-1,use)%use
            assert H(r,1)%use==0
            if d>10**9:
                assert 2*d*z>use
                a,b,q0,q1=r,use,1,0
                while b:
                    k,t=divmod(a,b);a,b=b,t;q0,q1=q1,q0+k*q1
                    assert q1!=z
            o.write(f'N -1 {n}\n')
            for line in slices(use,r,z):o.write('L '+' '.join(map(str,line))+'\n')
            print('positive point',d,z,n,43,'partial lattice',use,flush=True)
    print('triangles',len(rows),'cap',Z,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
