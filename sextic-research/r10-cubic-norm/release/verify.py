"""Verify three cubic descent certificates, with no Python package dependencies."""
from functools import lru_cache
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path
import argparse,json,subprocess
HERE=Path(__file__).resolve().parent
PRIMES=json.loads((HERE/'primes.json').read_text())

@lru_cache(None)
def prime(p):
    if p<100:return p>=2 and all(p%k for k in range(2,isqrt(p)+1))
    g,fs=PRIMES[str(p)]
    assert len({q for q,e in fs})==len(fs) and all(e>0 and prime(q)for q,e in fs)
    assert prod(q**e for q,e in fs)==p-1
    return pow(g,p-1,p)==1 and all(pow(g,(p-1)//q,p)!=1 for q,e in fs)

def valunit(x,p):
    assert x!=0
    e=0
    while x%p==0:x//=p;e+=1
    return e,x

def cube(n,d,p):
    if not n:return True
    a,u=valunit(n,p);b,v=valunit(d,p)
    if (a-b)%3:return False
    if p==3:return u*pow(v,-1,9)%9 in (1,8)
    return p%3==2 or pow(u*pow(v,-1,p)%p,(p-1)//3,p)==1

def co(cs):
    a=cs['a'];b=cs['b']
    return 15*a*a,15*a**4,a**6+32*b**6

def local(cs):
    a,b,c=co(cs);C=32*cs['N'];disc=a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
    assert disc==cs['polynomial_discriminant'] and disc==cs['field_disc']*cs['field_index']**2
    bad={3}
    for name,integer in [('discriminant_factors',disc),('C_factors',C)]:
        fs=cs[name]
        assert all(e>0 and prime(p)for p,e in fs) and len(set(p for p,e in fs))==len(fs)
        assert abs(integer)==prod(p**e for p,e in fs)
        bad.update(p for p,e in fs)
    assert bad==set(p for p,*_ in cs['local_witnesses'])
    for p,kind,*r in cs['local_witnesses']:
        if kind=='infinity':assert cube(C,1,p)
        elif kind=='simple':
            t,=r
            assert ((t+a)*t*t+b*t+c)%p==0 and (3*t*t+2*a*t+b)%p
        else:
            assert kind=='value'
            m,n=r
            assert n and gcd(m,n)==1 and cube(m**3+a*m*m*n+b*m*n*n+c*n**3,C,p)
    print('local',cs['seed'],sorted(bad),'all other primes have smooth genus-one reduction')

def f2mul(a,b,s,t,p):
    u,v=a;x,y=b
    return (u*x-v*y*t)%p,(u*y+v*x-v*y*s)%p

def f2symbol(a,s,t,p):
    z=(1,0);k=(p*p-1)//3
    while k:
        if k&1:z=f2mul(z,a,s,t,p)
        a=f2mul(a,a,s,t,p);k//=2
    return z

def evaluate(rep,fc,p,r,deg):
    """Evaluate an angular component at the simple linear factor or the complementary quadratic."""
    x,y,z,t=rep;a,b,c=fc
    def f(w):return ((w+a)*w+b)*w+c
    assert f(r)%p==0
    mod=p
    while True:
        s=(a+r)%mod;w=(b+r*s)%mod
        values=[(x+y*r+z*r*r)%mod]if deg==1 else[(x-z*w)%mod,(y-z*s)%mod]
        if any(values):break
        mod*=mod
        r=(r-f(r)*pow(3*r*r+2*a*r+b,-1,mod))%mod
        assert f(r)%mod==0
    k=min(valunit(v,p)[0] for v in values if v)
    e,d=valunit(t,p)
    units=[(v//p**k)*pow(d,-1,p)%p for v in values]
    chi=pow(units[0],(p-1)//3,p)if deg==1 else f2symbol(units,s%p,w%p,p)
    return (k-e)%3,chi

def selected19(cs):
    R=(7,1,17);fc=co(cs);reps=cs['representatives']
    for a in reps[-2:]:
        v=[evaluate(a,fc,19,r,1)for r in R]
        assert all(e==0 for e,g in v) and len(set(g for e,g in v))==1
    for i,j in enumerate(R):
        ch=[evaluate(reps[i],fc,19,r,1)for r in R]
        assert [e for e,g in ch]==[int(r==j)for r in R]
        u,v=[k for k,r in enumerate(R)if r!=j]
        got=ch[u][1]*pow(ch[v][1],-1,19)%19
        want=pow((j-R[u])*pow(j-R[v],-1,19)%19,6,19)
        assert got!=want
        print('root at 19',j,'source and candidate symbols',want,got)

def selected2(cs):
    fc=co(cs);reps=cs['representatives'];idx=cs['seed']
    cases=set(product(range(2),range(3),range(3)))if idx==241 else set(product(range(3),range(3),range(3),range(3)))
    for p in ([11]if idx==241 else [11,839]):
        qrows=[v for v in cs['places']if v[0]==p]
        assert sorted((e,g)for _,e,g,r in qrows)==[(1,1),(1,2)] and p%3==2
        r=next(r for q,e,g,r in qrows if g==1)
        a,b,c=fc;s=(a+r)%p;t=(b+r*s)%p
        assert pow((s*s-4*t)%p,(p-1)//2,p)==p-1
        target=f2symbol((r,-1),s,t,p)
        gr=[evaluate(z,fc,p,r,2)for z in reps]
        assert all(k==0 for k,y in gr)
        chars=[y for k,y in gr];new=set()
        for cc in cases:
            h=chars[cc[0]]
            for k,u in enumerate(cc[1:]):
                for _ in range(u):h=f2mul(h,chars[len(chars)-len(cc)+1+k],s,t,p)
            if h==target:new.add(cc)
        print('quadratic at',p,'source symbol',target,'candidates',len(cases),'to',len(new))
        cases=new
    assert not cases

def cover(cs):
    places=cs['places'];fs=dict(cs['C_factors']);primes=sorted(set(p for p,*_ in places))
    assert set(primes)==set(fs)|{2}
    assert cs['field_index']==16 and gcd(prod(cs['class_group']),3)==1
    blocks=[]
    for p in primes:
        sub=[(g,r)for q,e,g,r in places if p==q];nu=fs.get(p,0)%3
        if p==2:
            opts=[v for v in product(range(3),repeat=len(sub))if sum(x*g for x,(g,r)in zip(v,sub))%3==nu]
        elif nu:
            opts=[tuple(nu*int(i==j) for i in range(len(sub)))for j,(g,r)in enumerate(sub)if g==1]
        else:opts=[(0,)*len(sub)]
        blocks.append(opts)
    need={tuple(i for sub in v for i in sub)for v in product(*blocks)}
    assert [p for p,*_ in places]==sorted(p for p,*_ in places)
    b=[v for name,v in zip(cs['names'],cs['valuations'])if name.startswith('beta')]
    extra=[v for name,v in zip(cs['names'],cs['valuations'])if name=='dyadic'] or [[0]*len(places)]
    assert len(extra)==1
    covered={tuple((i+k*j)%3 for i,j in zip(v,extra[0]))for v in b for k in range(3)}
    assert covered==need
    assert all(not any(v)for name,v in zip(cs['names'],cs['valuations'])if name.startswith('unit'))
    print('all',len(need),'ideal allocations covered')

def unit_rank(cs):
    rank=1 if cs['field_disc']<0 else 2
    reps=cs['representatives'][-rank:]
    a,b,c=co(cs);conditions=[]
    for p in range(7,2000,3):
        if any(p%k==0 for k in range(2,isqrt(p)+1)) or cs['polynomial_discriminant']%p==0:continue
        g=next(k for k in range(2,p)if pow(k,(p-1)//3,p)!=1)
        mu=[pow(g,(p-1)//3*i,p)for i in range(3)]
        for r in range(p):
            if ((r+a)*r*r+b*r+c)%p:continue
            v=[evaluate(z,(a,b,c),p,r,1)for z in reps]
            assert all(e==0 for e,t in v)
            conditions.append(tuple(mu.index(t)for e,t in v))
            if all(any(sum(i*j for i,j in zip(row,weights))%3 for row in conditions)
                   for weights in product(range(3),repeat=rank)if any(weights)):
                print('independent virtual unit classes witnessed by split components through',p)
                return
    raise AssertionError('virtual unit rank not certified')

def main():
    p=argparse.ArgumentParser();p.add_argument('--gp');p.add_argument('--just',type=int);p.add_argument('--controls',action='store_true')
    args=p.parse_args()
    for cs in json.loads((HERE/'cases.json').read_text()):
        if args.just is not None and cs['seed']!=args.just:continue
        local(cs);cover(cs);unit_rank(cs)
        if cs['seed']==3:selected19(cs)
        else:selected2(cs)
        if args.gp:
            pack=[cs[n]for n in ('seed','a','b','field_disc','field_index','class_group','places','valuations','representatives')]
            src=(HERE/'verify.gp').read_text()+'\ncertcase('+json.dumps(pack)+');\n'
            if args.controls:
                src+=(HERE/'controls.gp').read_text()+'\nctrlcase('+json.dumps(pack)+');\n'
            job=subprocess.run([args.gp,'-fq','-s','256M'],input=src,text=True,capture_output=True,check=True)
            assert not job.stderr and 'certified' in job.stdout,job.stderr
            print(job.stdout.strip())
if __name__=='__main__':main()
