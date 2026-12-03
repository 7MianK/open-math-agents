"""At ramified primes dividing H, compare with the two possible leading terms."""
from math import gcd,isqrt
from sympy import factorint
from ramified import val
from descent_ratio import ROOT
import json

def q_unit(a,p):
    if a==0:return (999999999,0)
    return val(a,p)
def cl(d,p,rep):
    a,b,t=rep; va,ua=q_unit(a,p);vb,ub=q_unit(b,p);vt,ut=val(t,p)
    D=(-d//p)%p
    if 2*va<2*vb+1:e,u,w=2*(va-vt),ua,va-vt
    else:e,u,w=2*(vb-vt)+1,ub,vb-vt
    return e%3,pow(u*pow(ut,-1,p)*pow(D,-w,p)%p,(p-1)//gcd(3,p-1),p)

def test(row,alive):
    d,n,c=row['D'],row['N'],row['H'];h=isqrt(c//d);ss=[]
    for p in factorint(d):
        p=int(p)
        if p<=3:continue
        e,uu=val(c,p);vn,nn=val(n,p);assert e%2
        sixth=lambda m:pow(m%p,(p-1)//gcd(6,p-1),p)==1
        allowed=set()
        if vn%6==0 and sixth(nn):allowed.add(cl(d,p,(1,0,1)))
        if (e-vn)%6==0 and sixth(uu*pow(nn,-1,p)):allowed.add(cl(d,p,(0,h,1)))
        new=[i for i in alive if cl(d,p,row['reps'][i]) in allowed]
        if len(new)!=len(alive):ss.append([p,len(new)])
        alive=new
        if not alive:break
    return alive,ss
if __name__=='__main__':
    for line in (ROOT/'ramified.jsonl').read_text().splitlines():
        x=json.loads(line)
        path=ROOT/('case-{}-{}-{}.json'.format(x['F'],x['U'],x['V']))
        r=json.loads(path.read_text());z,h=test(r,x['survivors'])
        print(json.dumps(dict(F=r['F'],U=r['U'],V=r['V'],stages=h,survivors=z),separators=(',',':')))
