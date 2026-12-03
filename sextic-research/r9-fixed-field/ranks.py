import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from math import gcd
sys.path.insert(0,'.')
from target import simple,gp
def check(row):
 d,a,b,x,y,z,k=row;g=gcd(x+y,z);t=Fraction(x-y,g);h=Fraction(k,g**3)
 A=9*d*a*a;B=6*d*a**4;C=A*d*(a**6+32*b**6)
 X=A*t*t;Y=4*d*A*t*h
 cmd=f'default(parisizemax,2^29);\nE=ellinit([0,{B},0,{C},0]);P=[{X},{Y}];F=ellminimalmodel(E,&v);print([v,F[1..5]]);\nprint(ellrank(F,0,[ellchangepoint(P,v)]));quit\n'
 try:
  o=subprocess.run([gp,'-fq'],input=cmd,text=True,capture_output=True,timeout=90);return row[:3],o.stdout,o.stderr
 except subprocess.TimeoutExpired as e: return row[:3],'timeout',e.stdout
if __name__=='__main__':
 rows=simple()
 vals=[next(row for row in rows if row[:3]==s) for s in [(2,420,137),(2,330,7),(1,7,6)]]
 with ThreadPoolExecutor(max_workers=3) as pool:
  for item in pool.map(check,vals): print(item,flush=True)
