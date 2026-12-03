"""Normalised F and A for the curve u^6+65v^6=(F^6-65A^6)t^6."""
from math import gcd
from pathlib import Path
import argparse, json, subprocess
from sympy import primerange

def finite_tests():
    moduli=[64,729,49,25,169]
    for p in primerange(11,399):
        if p!=13 and pow(-65,(p-1)//gcd(6,p-1),p)!=1:
            moduli.append(p)
    tests=[]
    for m in moduli:
        residues={pow(x,6,m) for x in range(m)}
        values={(x+65*y)%m for x in residues for y in residues}
        if len(values)<m:tests.append((m,values))
    return tests

def generate(height):
    tests=finite_tests()
    rows=[]
    total=0
    for f in range(2,height+1):
        if gcd(f,42)!=1:continue
        h=f**6
        for a in range(21,(f+1)//2,21):
            if gcd(f,a)!=1:continue
            d=h-65*a**6
            if d<=0:break
            total+=1
            if all(d%m in values for m,values in tests):rows.append([f,a,d])
    return total,rows

def signed_targets(rows,gp):
    expr='''{find(d)=my(ff=factor(d),out=[],N=1);for(i=1,matsize(ff)[1],my(p=ff[i,1],e=ff[i,2]%6);if(!isprime(p),error("non-prime"));if(!e,next);if(260%p==0,if(e!=1,return([])),if(!ispower(Mod(-65,p),6),return([])));N*=p^e;out=concat(out,[[p,e]]));[N,out];}
'''
    run=subprocess.run([gp,'-fq','-s','128M'],input=expr+''.join(f'print(find({n}));\n' for f,a,n in rows),capture_output=True,text=True,check=True)
    assert not run.stderr,run.stderr
    return [[f,a,n,*data] for (f,a,n),s in zip(rows,run.stdout.splitlines(),strict=True) if (data:=json.loads(s))]

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('height',type=int);ap.add_argument('gp');args=ap.parse_args()
    total,rows=generate(args.height)
    final=signed_targets(rows,args.gp)
    Path(f'bad-support-{args.height}.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in final))
    print(json.dumps({'height':args.height,'endpoint_pairs':total,'small_local':len(rows),'factor_local':len(final)}))
