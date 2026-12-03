from pathlib import Path
from math import prod,isqrt
from field_data import ROOT
import sys,json
def reduce(v,w,det):
    dot=lambda a,b:a[0]*b[0]+a[1]*b[1]
    while True:
        if dot(w,w)<dot(v,v):v,w=w,v
        a=dot(v,w);b=dot(v,v)
        if 2*abs(a)<=b:break
        k=(2*a+b)//(2*b);w=(w[0]-k*v[0],w[1]-k*v[1])
    if v[0]*w[1]-v[1]*w[0]<0:w=(-w[0],-w[1])
    assert v[0]*w[1]-v[1]*w[0]==det
    return v,w
def lines(den,M,r,B):
    D=den*M
    (a,b),(c,e)=reduce((M,0),(r*den%M,den),D)
    corners=(-b*B,b*B,(a-b)*B,(a+b)*B)
    for j in range(-(-min(corners)//D),max(corners)//D+1):
        lo,hi=-10**80,10**80
        for u,t in [(a,-B-c*j),(-a,-B+c*j),(b,1-e*j),(-b,-B+e*j)]:
            if u>0:lo=max(lo,-(-t//u))
            elif u<0:hi=min(hi,t//u)
            elif t>0:hi=lo-1;break
        if lo<=hi:
            x,z=a*lo+c*j,b*lo+e*j;xx,zz=a*hi+c*j,b*hi+e*j
            assert abs(x)<=B and abs(xx)<=B and 0<z<=B and 0<zz<=B
            yield x,z,a if hi>lo else 0,b if hi>lo else 0,hi-lo+1
def masks(f,rs):
    dirs=[(1,1,0)]
    for p in f:
        ndirs=[]
        for den,M,r in dirs:
            ndirs.append((den*p,M,r))
            n=M*p;inv=pow(M,-1,p)
            ndirs.extend((den,n,r+M*((u-r)*inv%p)) for u in rs[p])
        dirs=ndirs
    return dirs
def generate(B,dynamic=0,joint=0):
    data=json.loads((ROOT/'fields.json').read_text())
    fs={int(k):v for k,v in data['factors'].items()}
    rs={int(m):{int(p):v for p,v in vv.items()} for m,vv in data['roots'].items()}
    cnt=0
    prefix='dynamic-' if dynamic else ''
    priority={int(i) for i in json.loads((ROOT/'joint-labels.json').read_text())} if joint else set()
    bounds=[]
    with (ROOT/f'{prefix}lines.tmp').open('w') as o:
        for i,(n,k,fab) in enumerate(data['rows']):
            for m in (2,3):
                # Exclude 2 and 3 from lattice generation; exact verification includes them.
                f=[p for p in fs[k] if p>3]
                box=max(B,isqrt(k*(joint if i in priority else dynamic)**2)) if fab else min(B,20000)
                if fab:bounds.append(box)
                o.write(f'N {i} {m} {k}\n')
                ds=masks(f,rs[m])
                for den,M,r in ds:
                    if den>box:continue
                    for line in lines(den,M,r,box):
                        o.write('L '+' '.join(map(str,line))+'\n')
                        if fab:cnt+=line[-1]
    print('candidate vectors',cnt,'bounds',min(bounds),max(bounds),'extra-scaled',dynamic,joint,flush=True)
if __name__=='__main__':generate(*map(int,sys.argv[1:]))
