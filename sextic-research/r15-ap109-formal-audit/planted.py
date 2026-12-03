"""Two genuine AP-cover controls for the simultaneous local tangent-and-cube test."""
from identities import *
from functools import reduce
import importlib.util,sys
from math import lcm
from sympy import Matrix
def inv(z):
 cols=[mult(z,h) for h in [(1,0,0),(0,1,0),(0,0,1)]]
 return tuple(map(Q,Matrix(cols).T.inv()[:,0]))
def pack(v):
 den=lcm(*[Q(t).denominator for t in v])
 return [int(t*den) for t in v]+[den]
def run():
 path=root.parent/'r15-ap109-audit'/'audit.py'
 sp=importlib.util.spec_from_file_location('direct_residue',path);rr=importlib.util.module_from_spec(sp);sp.loader.exec_module(rr)
 z0=(0,1,0);baseg=(2,-4,0); out=[]
 for beta in [(1,0,0),(3,1,0),(2,1,0)]:
  h=mult(mult(beta,beta),beta);w=inv(h)
  gamma=mult(baseg,mult(w,w));u=sx(w,2);t=sx(w,-2)
  j=sx(mult(z0,w),16);jp=sx(w,8)
  assert minus(mult(u,u),sx(mult(z0,mult(t,t)),2))==sx(gamma,2)
  assert mult(gamma,mult(h,h))==baseg
  for p in (23,43,103):
   rr.gamma=pack(gamma);sg,allow,dirs,zeros=rr.good(p,(pack(u),pack(t)))
   fs=[rr.Field(p,f) for f,e in rr.factors(p)]
   assert (pow(2,-1,p),1) in dirs
   cls=sum(F.char(F.value(pack(j)))<<i for i,F in enumerate(fs))
   cls2=sum(F.char(F.value(pack(jp)))<<i for i,F in enumerate(fs))
   assert cls in allow and cls2 in allow
   # All rationally rescaled signs are in the allowed set as well.
   for a in range(1,p):
    m=sum(F.char(F.scale(a,F.value(pack(j))))<<i for i,F in enumerate(fs));assert m in allow
   out.append([beta,p,cls,cls2,sorted(allow),len(dirs),zeros])
 (root/'planted.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('three actual source points, all three tested primes and all rational gauges passed')
if __name__=='__main__':run()
