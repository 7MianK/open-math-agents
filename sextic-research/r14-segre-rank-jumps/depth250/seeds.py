from math import gcd
from pathlib import Path
import subprocess, json
from collections import Counter
from sympy import factorint
from functools import cache
ROOT=Path(__file__).resolve().parent
GP='/tmp/sextic-pari/usr/bin/gp'
def valuation(x,p):
    k=0
    while x%p==0:x//=p;k+=1
    return k,x
def local3(s,t,f):
    e,u=valuation(s,3);v,_=valuation(f,3)
    if e>6*v or e<6*v:return True
    if u%9==2:return False
    return valuation(t,3)[0]%6==0
def gen(H):
    rows=[]
    for f in range(2,H+1):
        for a in range(1,f):
            for b in range(a,f):
                s=a**6+b**6;t=f**6-s
                if t<=0 or gcd(f,gcd(a,b))>1:continue
                rows.append((a,b,f,s,t,local3(s,t,f)))
    return rows
def cubicfree(rows):
    inputs=set(z for _,_,_,s,t,_ in rows for z in [s,t]);ss=sorted(inputs)
    proc=subprocess.run([GP,'-fq'],input=''.join(f'f=factor({t});print([Vec(f[,1]~),Vec(f[,2]~)]);\n' for t in ss),text=True,capture_output=True)
    assert not proc.stderr
    fs={n:Counter(dict(zip(*json.loads(l)))) for n,l in zip(ss,proc.stdout.splitlines(),strict=True)}
    out=[]
    for a,b,f,s,t,ok in rows:
        fs0=fs[s]+fs[t];c=1
        for p,e in fs0.items():c*=p**(e//3)
        k=s*t//c**3
        out.append((k,a,b,f,s,t,c,ok))
    return sorted(out)
if __name__=='__main__':
    data=cubicfree(gen(24));(ROOT/'seeds.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(len(data));print([x[:4] for x in data if x[-1]][:35])
