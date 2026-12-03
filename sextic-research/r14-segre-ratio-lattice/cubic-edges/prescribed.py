"""Find a small point in the marked cyclic subgroup with the prescribed local sixth-power coset."""
from pathlib import Path
from fractions import Fraction as Q
from math import gcd
import sys,json,subprocess
from construct import rr,GP
ROOT=Path(__file__).resolve().parent;sys.set_int_max_str_digits(0)
def find(cap,height,primes):
    def gp_unit(p):
        return 'u%8==1' if p==2 else 'u%9==1' if p==3 else f'Mod(u,{p})^{(p-1)//gcd(6,p-1)}==1'
    cmds=[];rows=[]
    for b in range(2,cap+1):
        for a in range(1,b):
            if gcd(a,b)!=1:continue
            k=a**6+b**6;P=(Q(12*k,a*a+b*b),Q(36*k*(a*a-b*b),a*a+b*b));idx=len(rows);rows.append((a,b,k,P))
            for p in primes:
                v='['+','.join(f'{x}+O({p}^120)' for x in P)+']'
                w=f'''pr={p};K={k};E=ellinit([0,-432*K^2]+vector(2,i,O(pr^120)));P={v};sol=List();for(i=1,{height},Z=ellmul(E,P,i);if(#Z==1,next);x=Z[1];y=Z[2];if(!x||!y,next);h=y*(y^2+3888*K^2)/(216*x^3);if(!h || padicprec(h,pr)-valuation(h,pr)<4,next);t=valuation(h,pr);if(t%6,next);forstep(sg=-1,1,2,u=lift(sg*h/pr^t);if({gp_unit(p)},listput(sol,sg*i))));print(Vec(sol));'''
                cmds.append(w)
    data=subprocess.run([GP,'-fq','-s','150M'],input='\n'.join(cmds)+'\n',text=True,capture_output=True,check=True)
    assert not data.stderr,data.stderr
    arr=[set(json.loads(l)) for l in data.stdout.splitlines()]
    candidates=sorted((abs(m),b,a,m,k,P) for i,(a,b,k,P) in enumerate(rows) for m in set.intersection(*arr[len(primes)*i:len(primes)*(i+1)]))
    for _,b,a,m,k,P in candidates:
        x,y=rr.mul(m,P);f,e=Q(36*k+y,6*x),Q(36*k-y,6*x)
        if not f>e>0:continue
        assert f**3+e**3==k
        h=(f**3-e**3)/2;checks=[]
        for p in primes:
            n,d=h.as_integer_ratio();v=0
            while n%p==0:n//=p;v+=1
            while d%p==0:d//=p;v-=1
            q=8 if p==2 else 9 if p==3 else p;u=n*pow(d,-1,q)%q
            assert not v%6 and (u==1 if p<=3 else pow(u,(p-1)//gcd(6,p-1),p)==1)
            checks.append([p,v,u])
        out=dict(a=a,b=b,m=m,primes=primes,F=rr.vec((f,e)),valuations=checks)
        path=ROOT/('prescribed-'+'-'.join(map(str,primes))+'.json');path.write_text(json.dumps(out,separators=(',',':'))+'\n')
        print(a,b,m,len(str(f.numerator)),checks);return
    print('No hit in this finite cyclic-point table')
if __name__=='__main__':find(int(sys.argv[1]),int(sys.argv[2]),list(map(int,sys.argv[3:])))
