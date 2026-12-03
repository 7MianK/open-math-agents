"""Check both reciprocal elliptic quotients, starting from easiest root-number combinations."""
import argparse,itertools,json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from fractions import Fraction
from math import gcd
from short import ROOT,seeds
GP='/tmp/sextic-pari/usr/bin/gp'
def models(a,b,N):
    K=32*N;q=a**6+32*b**6
    return [[0,15*a*a*K,0,15*a**4*K*K,q*K**3],[0,15*a**4*K,0,15*a*a*q*K*K,q*q*K**3]]
def gp(code,timeout):
    r=subprocess.run([GP,'-fq','-s','96M'],input=code,text=True,capture_output=True,timeout=timeout)
    if r.returncode or r.stderr:raise RuntimeError(str(r.stderr)[:300])
    return [json.loads(s) for s in r.stdout.splitlines()]
def rankspec(job):
    j,E=job
    try:return j,gp(f'E=ellminimalmodel(ellinit({E})); r=ellrank(E);print([r[1],r[2],r[3],#r[4],elltors(E)[1]]);\n',45)[0]
    except (RuntimeError,subprocess.TimeoutExpired) as e:return j,{'error':type(e).__name__}
def planted(row):
    d,a,b,x,y,z,k=row;g=gcd(x+y,z);t=Fraction(x-y,g);h=Fraction(k,g**3);A=9*d*a*a;B=6*d*a**4;C=A*d*(a**6+32*b**6)
    X=A*t*t;Y=4*d*A*t*h
    E=[0,B,0,C,0];o=gp(f'E=ellinit({E}); P=[{X},{Y}];print(if(ellisoncurve(E,P),ellorder(E,P),-1));\n',15)[0];return o
def do(H):
    data=json.loads((ROOT/f'candidates-{H}.json').read_text());rows={};jlist={}
    for r,i in data:
        d,a,b=r[:3]
        rows[d,a,b,i]=r
        for w,E in enumerate(models(a,b,seeds[i][0])):jlist[a,b,i,w]=E
    rootno=gp(''.join(f'print(ellrootno(ellminimalmodel(ellinit({E}))));\n' for E in jlist.values()),120)
    roots=dict(zip(jlist,rootno));orders={tuple(x[:3]):planted(x) for x,i in data}
    priority=sorted(jlist,key=lambda t:(roots[t[:3]+(0,)]!=-1 or roots[t[:3]+(1,)]!=-1,t))
    status={}
    # Distinct models are shared by several d-rows.
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks=[pool.submit(rankspec,(key,jlist[key])) for key in priority]
        for item in as_completed(tasks):
            key,result=item.result();status[key]=result
            print('rank',key,result,flush=True)
            paired=(key[0],key[1],key[2],1-key[3])
            if paired in status and isinstance(result,list) and isinstance(status[paired],list) and min(result[0],status[paired][0])>=1:
                print('three positive',key[:3],flush=True)
    out=[]
    for (d,a,b,i),r in rows.items():
        K=[(a,b,i,j) for j in (0,1)]
        out.append(dict(planted=r,index=i,order=orders[d,a,b],rootnos=[roots[v] for v in K],ranks=[status[v] for v in K]))
    (ROOT/f'ranks-{H}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':do(int(sys.argv[1]))
