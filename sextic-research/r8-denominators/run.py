"""Run the deterministic search and verify its per-denominator output."""
import argparse,json,subprocess,time,hashlib
from pathlib import Path
from math import gcd
from generate import seed,gaussian
DIR=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('first',type=int);p.add_argument('last',type=int);a=p.parse_args();assert 1<=a.first<=a.last<=10000
n=seed();rows=''.join(f'{n} {d} 0 0 0\n' for d in range(a.first,a.last+1));s=time.monotonic();r=subprocess.run([str(DIR/'search')],text=True,input=rows,capture_output=True,check=True);elapsed=time.monotonic()-s
lines=r.stdout.splitlines();witness=[];data=[];l=s2=z=y=hits=0
for line in lines:
 t=line.split()
 if t[0]=='WITNESS':
  d,xv,yv,zv=map(int,t[1:]);assert 0<xv<=yv<=zv and gcd(d,xv,yv,zv)==1 and xv**6+yv**6+zv**6==n*d**6;witness.append([d,xv,yv,zv]);continue
 d=a.first+len(data);assert t[0]==f'd={d}'
 bad=next((p for p in [2,3,7,31,67,79,139,223] if d%p==0),None)
 if bad:assert t[1:]==['LOCAL',str(bad)];l+=1
 else:
  assert t[1]=='SEARCHED' and len(t)==5;z0,y0,h0=map(int,t[2:]);assert 0<=h0<=y0;z+=z0;y+=y0;hits+=h0;s2+=1
 data.append(line)
assert len(data)==a.last-a.first+1 and hits==len(witness)
name=f'{a.first}-{a.last}';(DIR/f'run-{name}.txt').write_text(r.stdout)
out=dict(n=n,first=a.first,last=a.last,locally_excluded=l,exhaustively_searched=s2,z_candidates=z,y_candidates=y,witnesses=witness,elapsed_seconds=round(elapsed,3),rows_sha256=hashlib.sha256(r.stdout.encode()).hexdigest());(DIR/f'summary-{name}.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
