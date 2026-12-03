"""Generate elliptic points on the two-singleton square-norm branch."""
from math import gcd,isqrt
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,json,shutil
here=Path(__file__).resolve().parent
gp=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'

def run(K,triangle=None,N=4):
    d,e,c=triangle or (0,0,1)
    s=f"""K={K};E=ellinit([0,4,0,16*K,16*K^2]);t=elltors(E);r=ellrank(E);g=r[4];pp=t[3][1];
print([r[1],r[2],t[1],#g]);test(P)={{if(#P<2||P[1]==0,return(0));my(x=P[1],y=P[2],aa=-(4*K+y)/(2*x),bb=-(4*K-y)/(2*x),ff=-(4*K+x)/x);if(aa<=1||bb<=1,return(0));if(issquare(aa)&&issquare(bb)&&issquare(ff),print("HIT ",[aa,bb,ff]));return(1+issquare(aa)+issquare(bb)+issquare(ff));}};
T=List(); v=vector(5); forvec(ii=vector(#g,j,[-{N},{N}]),q=[0];for(j=1,#g,q=elladd(E,q,ellmul(E,g[j],ii[j])));for(i=0,t[2][1]-1,z=test(elladd(E,q,ellmul(E,pp,i)));v[z+1]++));print(v);
"""
    try:cp=subprocess.run([gp,'-fq','-s','128M'],input=s,text=True,capture_output=True,timeout=30)
    except subprocess.TimeoutExpired:return [triangle,'timeout']
    assert not cp.stderr,(triangle,cp.stderr[:200])
    # First group generator torsion list assumed cyclic; PARI can detect exceptions separately.
    return [triangle,cp.stdout.strip().splitlines()]

def triangles(B):
    for m in range(2,isqrt(B)+1):
      for n in range(1,m):
        c=m*m+n*n
        if c>B or gcd(n,m)!=1 or (m-n)%2==0:continue
        d,e=sorted([m*m-n*n,2*m*n]);yield d,e,c
def todo(t):
    d,e,c=t
    return run(f'{c**4-d*d*e*e}/{c**4}',t)
if __name__=='__main__':
    B=int(sys.argv[1]) if len(sys.argv)>1 else 100
    with ThreadPoolExecutor(3) as pool:
        for r in pool.map(todo,triangles(B)):print(json.dumps(r),flush=True)
