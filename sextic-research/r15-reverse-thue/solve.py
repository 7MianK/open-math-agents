from pathlib import Path
import argparse,subprocess,shutil,tempfile,json
from collections import Counter
ROOT=Path(__file__).resolve().parent
GP=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
PRED='''
bad(n,q)={my(ff=factor(n));for(i=1,matsize(ff)[1],my(p=ff[i,1],v=ff[i,2],r=v%6,h=gcd(6,p-1),w=Mod(n/p^v,p));if(q%p==0,if((r!=0 && r!=1)|| (r==0 && w^((p-1)/h)!=1) || (r==1 && (-w/(q/p))^((p-1)/h)!=1),return([p,v]));,if(r && Mod(q,p)^((p-1)/h)!=1,return([p,v]))));return([0,0]);};
'''
THUE='''
one(n)={my(s=thue(T,n));print([n,s]);};
'''
def run(q,path,outpath):
    triples=[tuple(map(int,l.split())) for l in path.read_text().splitlines()]
    ns=sorted(set(x[-1] for x in triples))
    script=PRED+''.join(f'print([{n},bad({n},{q})]);\n' for n in ns)
    run=subprocess.run([GP,'-fq','-s','128M'],input=script,text=True,capture_output=True,check=True)
    assert not run.stderr,run.stderr
    pre=[json.loads(l) for l in run.stdout.splitlines()]
    assert [t[0] for t in pre]==ns
    first={n:p for n,p in pre}
    live=[n for n,p in pre if p[0]==0]
    outpath.with_suffix('.local.json').write_text(json.dumps(pre,separators=(',',':'))+'\n')
    print('distinct inputs',len(ns),'passed prime support',len(live),flush=True)
    ss=f'T=thueinit(x^3-{q},1);\n'+THUE+''.join(f'one({n});\n' for n in live)
    run=subprocess.run([GP,'-fq','-s','256M'],input=ss,text=True,capture_output=True,check=True)
    assert not run.stderr,run.stderr
    sols=[json.loads(l) for l in run.stdout.splitlines()]
    assert [t[0] for t in sols]==live and all(x**3-q*y**3==n for n,S in sols for x,y in S)
    outpath.write_text(json.dumps(sols,separators=(',',':'))+'\n')
    from math import isqrt
    hits=[(n,x,y) for n,S in sols for x,y in S if x>0 and y>0 and isqrt(x)**2==x and isqrt(y)**2==y]
    print('Thue integer solutions',sum(len(s) for _,s in sols),'nonempty',sum(bool(s) for _,s in sols),'hits',hits,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('q',type=int);p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();run(a.q,a.input,a.output)
