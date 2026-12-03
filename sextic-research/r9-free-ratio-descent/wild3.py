"""Cube classes in the unramified split or inert algebra at 3, including poles."""
from math import isqrt
import json
from ramified import val,ROOT
def uv(x,y):
    return (x%9,y%9)
def mod9_cl(u):
    return min(u%9,(-u)%9)
def split_roots(d,prec):
    u=1;m=3
    assert d%3==2
    while m<3**prec:
        u+=m*((-((d+u*u)//m)*pow(2*u,-1,3))%3);m*=3
    return u,m
def spcl(d,rep):
    a,b,t=rep;h=val(a*a+d*b*b,3)[0];z,m=split_roots(d,h+2)
    vt,ut=val(t,3);result=[]
    for w in ((a+b*z)%m,(a-b*z)%m):
        h,u=val(w,3)
        result.append(((h-vt)%3,mod9_cl(u*pow(ut,-1,9))))
    return tuple(result)
def incl(d,rep):
    a,b,t=rep;v=val(t,3)[0]
    k=min(val(x,3)[0] for x in (a,b) if x)
    a,b=a//3**k,b//3**k
    a,b=uv(a*pow(t//3**v,-1,9),b*pow(t//3**v,-1,9))
    def mul(u,v):
        i,j=u;x,y=v;return uv(i*x-d*j*y,i*y+j*x)
    cubes={mul(mul((i,j),(i,j)),(i,j)) for i in range(9) for j in range(9) if i%3 or j%3}
    assert len(cubes)==8
    return (k-v)%3,min(mul((a,b),w) for w in cubes)
def test(row,alive):
    c,n,d=row['H'],row['N'],row['D'];h=isqrt(c//d)
    assert c%3 and d%3
    e,u=val(n,3);sp=d%3==2;fn=spcl if sp else incl;allowed=set()
    if e%6==0 and u%9==1:allowed.add(fn(d,(1,0,1)))
    if e%6==0 and c%9==u%9:allowed.add(fn(d,(0,h,1)))
    if sp:
        r,m=split_roots(d,2)
        for y in (1,-1):
            alpha=[y+h*r,y-h*r]
            idx=0 if alpha[0]%3 else 1
            unit=alpha[idx]%9
            pair=[None,None];pair[idx]=(0,mod9_cl(unit))
            pair[1-idx]=(e%3,mod9_cl(u*pow(unit,-1,9)))
            allowed.add(tuple(pair))
    else:
        if e%6==0:
            for y in (-1,1):
                if (c+y*y-u)%9==0:allowed.add(fn(d,(y,h,1)))
    return [i for i in alive if fn(d,row['reps'][i]) in allowed]
if __name__=='__main__':
    for line in (ROOT/'coeff.jsonl').read_text().splitlines():
        x=json.loads(line);path=ROOT/('case-{}-{}-{}.json'.format(x['F'],x['U'],x['V']));r=json.loads(path.read_text())
        z=test(r,x['survivors'])
        print(json.dumps(dict(F=r['F'],U=r['U'],V=r['V'],survivors=z),separators=(',',':')))
