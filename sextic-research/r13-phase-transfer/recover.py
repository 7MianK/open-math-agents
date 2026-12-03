from fractions import Fraction as Q
from itertools import repeat
from math import gcd,isqrt
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys
from scan import triangles
here=Path(__file__).resolve().parent
def sqrt(x):
 a,b=isqrt(x.numerator),isqrt(x.denominator)
 return Q(a,b) if a*a*x.denominator==b*b*x.numerator else None
def inspect(k,t):
 b=t*t;z=sqrt((b+1)**2+4*k/(b-1))
 if z is None:return None
 A=sqrt((1-b+z)/2);F=sqrt((b-1+z)/2)
 return [str(z),str(A),str(F)]
def one(row,H):
 i,dt,k=row;proc=subprocess.run([str(here/'recover.app'),str(H),str(i),str(k.numerator),str(k.denominator)],capture_output=True,check=True,text=True)
 found=[]
 for ln in proc.stdout.splitlines():
    _,u,v=map(int,ln.split());t=Q(u,v)
    ans=inspect(k,t)
    if ans:found.append((str(t),ans))
 return [dt,len(proc.stdout.splitlines()),found]
if __name__=='__main__':
 H=int(sys.argv[1])
 shapes=[(i,(d,e,c),Q(c**4-d*d*e*e,c**4)) for i,(d,e,c) in enumerate(triangles(250))]
 shapes.append((-1,(0,0,0),Q(12966940800,13841287201)))
 with ThreadPoolExecutor(3) as pool:
  for row in pool.map(one,shapes,repeat(H)):print(row,flush=True)
