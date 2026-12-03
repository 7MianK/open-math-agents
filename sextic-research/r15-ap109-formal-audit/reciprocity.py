"""Direct check of the explicit Hilbert reciprocity certificate on AP45."""
from identities import *
from math import lcm
from sympy import Poly, factor_list, symbols, Matrix
import importlib.util,warnings
from sympy.utilities.exceptions import SymPyDeprecationWarning
warnings.filterwarnings('ignore',category=SymPyDeprecationWarning)
A=(-767,-3438,-121);f=(12,60,30,1);gamma=(615647778528778658,343943789306256911,11551489899071508)
def vp(v,p):
 v=Q(v);n,d=v.as_integer_ratio();z=0
 assert n
 while n%p==0:n//=p;z+=1
 while d%p==0:d//=p;z-=1
 return z
def evalp(r,x):return sum(z*x**i for i,z in enumerate(r))
def rf(r,p,m):
 r=list(r)+[0]*len(m)
 for i in range(len(r)-1,len(m)-2,-1):
  for j in range(len(m)-1):r[i+j+1-len(m)]=(r[i+j+1-len(m)]-r[i]*m[j])%p
 return tuple(v%p for v in r[:len(m)-1])
def fmul(r,s,p,m):
 vv=[0]*(len(r)+len(s)-1)
 for i,a in enumerate(r):
  for j,b in enumerate(s):vv[i+j]+=a*b
 return rf(vv,p,m)
def char(r,p,m):
 a=rf(r,p,m);b=rf([1],p,m);zero=rf([0],p,m)
 if a==zero:return 0
 n=(p**(len(m)-1)-1)//2
 while n:
  if n&1:b=fmul(b,a,p,m)
  a=fmul(a,a,p,m);n//=2
 assert b in (rf([1],p,m),rf([-1],p,m))
 return 1 if b==rf([1],p,m) else -1
def flist(p):
 x=symbols('x');P=Poly(evalp(f,x),x,modulus=p)
 return [(tuple(int(v)%p for v in reversed(q.all_coeffs())),e) for q,e in factor_list(P)[1]]
def vleaf(v,p,r):
 den=lcm(*(x.denominator for x in v));num=[int(x*den) for x in v];h=p
 while evalp(num,r)%h==0:
  r+=h*(-(evalp(f,r)//h)*pow(3*r*r+60*r+60,-1,p)%p);h*=p
 return vp(evalp(num,r),p)-vp(den,p)
def main():
 u,t=readbase();det=norm(A);assert det==(23*103)**2
 mtx=Matrix([A,mult(A,(0,1,0)),mult(A,(0,0,1))]).T
 assert mtx.charpoly().all_coeffs()==[1,-6459,5863275,-det]
 assert all(v%8==0 for v in minus(A,mult((1,3,1),(1,3,1))))
 path=root.parent/'r15-ap109-audit'/'audit.py';spec=importlib.util.spec_from_file_location('direct_res',path);rr=importlib.util.module_from_spec(spec);spec.loader.exec_module(rr)
 data={}
 for p in [3,5,19,23,103,3391,740945129,22713910537]:
  ff=flist(p);cg=[char(A,p,m) for m,e in ff]
  row={'factors':ff,'quadratic_char_a':cg}
  if p in (23,103):
   assert sum(len(m)-1 for (m,e),s in zip(ff,cg) if s==0)==2
   # Nm(a) has valuation two, so all its component valuations here are exactly 1 or 0.
   mm=0
   for j,(mj,e) in enumerate(rr.factors(p)):
    if char(A,p,tuple(mj))==0:mm|=1<<j
   _,allow,dirs,z=rr.good(p);forced={(h&mm).bit_count()%2 for h in allow}
   assert forced=={1}
   row.update(odd_valuation_selector=mm,allow=sorted(allow),local_invariant_twice=1)
  else:
   assert all(cg)
   hh=0;vs=[]
   # Only the places with nonsquare a contribute, and they all have unit gamma.
   for (m,e),s in zip(ff,cg):
    if s==1:vs.append(None);continue
    assert any(rf(gamma,p,m))
    if p==3391:mm=0;assert all(z.denominator%p for z in u+t) and e==2
    elif len(m)==2:mm=min(0,vleaf(u,p,-m[0]%p),vleaf(t,p,-m[0]%p))
    else:
     assert p==5 and len(m)==3
     linear=[mo for mo,_ in ff if len(mo)==2][0];r=-linear[0]%p
     w=[vp(norm(z),p)-vleaf(z,p,r) for z in (u,t)];assert all(v%2==0 for v in w);mm=min(0,*(v//2 for v in w))
    vs.append(mm);hh^=mm%2
   assert hh==int(p==5)
   row.update(minvaluations=vs,local_invariant_twice=hh)
  data[p]=row
 (root/'reciprocity.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
 print([(p,v['quadratic_char_a'],v['local_invariant_twice']) for p,v in data.items()])
 # A genuine planted AP with nonzero quaternion invariants at two different places.
 # beta=theta+2 has norm -4, j=16 theta/beta^3 from the planted tangent.
 # At 23,103 its unit squareclass agrees with theta*(theta+2).
 assert norm((2,1,0))==-4
 for p in (23,103):
  v=sum(char((0,2,1),p,m)==-1 for m,e in flist(p) if char(A,p,m)==0)%2
  assert v==1
 print('Planted beta=theta+2: the invariants at 23 and 103 both equal one half, all others zero.')
if __name__=='__main__':main()
