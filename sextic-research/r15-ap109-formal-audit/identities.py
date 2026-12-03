"""An independent power-basis check, a negative local parity control, and ungauged exhaustion."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from math import prod
import ast,re,json
root=Path(__file__).resolve().parent;source=root.parent/'r15-ap109'
def line(file,s):return next(x for x in (source/file).read_text().splitlines() if x.startswith('["'+s+'"'))
def readbase():
 s=line('second-good.txt','tangent')
 assert s==line('second-val.txt','tangent')
 t=ast.literal_eval(re.sub(r'(-?\d+/\d+)',r'"\1"',s))
 return [tuple(reversed(list(map(Q,v)))) for v in t[1:]]
def mult(x,y):
 z=[Q(0)]*5
 for i,a in enumerate(x):
  for j,b in enumerate(y):z[i+j]+=a*b
 for i in [4,3]:
  for j,c in enumerate([12,60,30]):z[i-3+j]-=c*z[i]
 return tuple(z[:3])
def sx(x,n):return tuple(v*n for v in x)
def minus(x,y):return tuple(a-b for a,b in zip(x,y))
def norm(x):
 v,w=mult(x,(0,1,0)),mult(x,(0,0,1))
 return x[0]*(v[1]*w[2]-v[2]*w[1])-x[1]*(v[0]*w[2]-v[2]*w[0])+x[2]*(v[0]*w[1]-v[1]*w[0])
def dot(mask,row):
 o=0
 for i,x in enumerate(row):
  if mask&(1<<i):o^=x
 return o
def run():
 u,t=readbase();b=(0,2,0);g=(615647778528778658,343943789306256911,11551489899071508);N=16829761372931924273
 assert minus(mult(u,u),mult(b,mult(t,t)))==sx(g,2)
 assert norm(g)==4*N and norm(b)==-96
 assert all(x!=0 for x in t) and any(u[i]*t[j]!=u[j]*t[i] for i,j in [(0,1),(0,2),(1,2)])
 good=[ast.literal_eval(x) for x in (source/'second-good.txt').read_text().splitlines() if x.startswith('["good"')]
 val=[ast.literal_eval(x) for x in (source/'second-val.txt').read_text().splitlines() if x.startswith('["val"')]
 rows=[(p,m,set(a)) for _,(p,f,m,a) in good if p in {23,103}]+[(p,m,set(a)) for _,p,m,a in val if p in {5,19,3391,740945129}]
 gs=ast.literal_eval(line('second-good.txt','base'))[2]
 assert all({z^dot(g,m) for z in a}==a for _,m,a in rows for g in gs)
 alive=list(range(1<<16));trace=[len(alive)]
 for p,m,a in rows:
  alive=[v for v in alive if dot(v,m) in a];trace.append(len(alive))
 assert not alive
 # Removing any one of these necessary places must produce a nonempty survivor.
 sensitivity=[]
 for i in range(len(rows)):
  n=sum(all(dot(v,m) in a for j,(_,m,a) in enumerate(rows) if j!=i) for v in range(1<<16))
  sensitivity.append(n)
 # Check both affine tangent values can have odd valuations at a pole of the chosen base point.
 t0=5;s=10
 u0=Q(1+t0*t0,2*t0);v0=Q(1-t0*t0,2*t0)
 X,Y,h=1+s*s,1-s*s,2*s
 j=u0*X-v0*Y-h; jp=u0*X-v0*Y+h
 assert j==5 and jp==45
 assert min(u0.denominator,v0.denominator)%5==0 and j*jp==(u0*Y-v0*X)**2
 data=dict(norm_gamma=int(norm(g)),nonconstant_u_over_t=True,places=[p for p,m,a in rows],unquotiented_counts=trace,remove_one=sensitivity,negative_control=[int(j),int(jp)])
 (root/'results.json').write_text(json.dumps(data,separators=(',',':'))+'\n');print(data)
if __name__=='__main__':run()
