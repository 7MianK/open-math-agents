"""Generate triples satisfying the complete inert-denominator support requirement."""
from math import gcd
from functools import cache
from pathlib import Path
import json
import subprocess
import sys
from seeds import ROOT,GP
ps=(2,3,7)
@cache
def wheel(mask):
    M=1;rr=[0]
    for j,p in enumerate(ps):
        if mask>>j&1:
            m=p**6;ss=[i for i in range(1,m) if pow(i,6,m)==1]
        else:
            m=p;ss=[0]
        rr=[r+M*((s-r)*pow(M,-1,m)%m) for s in ss for r in rr];M*=m
    return M,rr
def seeds(H,allH):
    for f in range(2,H+1):
        if gcd(f,42)!=1:continue
        arr=[]
        for i in range(8):
            m,r=wheel(i);arr.append([a for j in r for a in range(j*f%m or m,f,m)])
        for i in range(8):
            for j in range(i,8):
                if i&j:continue
                for a in arr[i]:
                    for b in arr[j]:
                        if a>b and i==j or gcd(f,gcd(a,b))!=1:continue
                        g=gcd(a,b)
                        if f>allH and max(a,b)//g>4:continue
                        s=a**6+b**6;t=f**6-s
                        if t<=0:continue
                        yield (min(a,b),max(a,b),f,s,t)
def main(H,small):
    rows=list(seeds(H,small)); print('raw',len(rows),flush=True)
    opts='''{find(s,t)=my(M=factor(t),k=1,D=1,u);for(i=1,matsize(M)[1],my(p=M[i,1],v=M[i,2]);if((p%4==3 && v%6)|| (p==2 && v%6>1),return([])));
M=factor(s*t);for(i=1,matsize(M)[1],k*=M[i,1]^(M[i,2]%3));[k,sqrtnint(s*t/k,3)];}
'''
    p=subprocess.run([GP,'-fq','-s','96M'],input=opts+''.join(f'print(find({s},{t}));\n' for a,b,f,s,t in rows),text=True,capture_output=True,check=True)
    assert not p.stderr,p.stderr
    good=[(q[0],a,b,f,s,t,q[1],True) for (a,b,f,s,t),l in zip(rows,p.stdout.splitlines(),strict=True) if(q:=json.loads(l))]
    good.sort();(ROOT/'viable.json').write_text(json.dumps(good,separators=(',',':'))+'\n')
    print('remain',len(good),good[:9])
if __name__=='__main__':main(*map(int,sys.argv[1:]))
