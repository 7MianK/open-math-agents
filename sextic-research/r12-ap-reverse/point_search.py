"""Construct and test points on the two elliptic quotients for the earliest free AP targets."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import repeat
from pathlib import Path
import json,subprocess,sys
from split_ap import H,ROOT,GP

def one(t):
    n=t['N'];controls=t.get('control')
    prog=f'n={n};\n'+r'''
{checkpt(P,m,side)=
if(#P<2||P[1]<=0||P[2]==0,return([]));
my(x=P[1]/(m*n),r,w);
if(!issquare(x,&r)||!r,return([]));
if(side==1 && r>=1 || side==2 && r<=1,return([]));
if(!ispower(abs(P[2])/(m*n^2),3,&w),return([]));
if(side==1,[numerator(r),denominator(r),numerator(w),denominator(w)],
             [denominator(r),numerator(r),numerator(w),denominator(w)]);}
{both(side,C)=my(m=if(side==1,2,3),E=ellinit([0,30*n,0,30*m*n^2,if(side==1,12,18)*n^3]),
 T=ellrankinit(E),cf=vector(#T[3],i,bnfcertify(T[3][i])), R=ellrank(T,1), pts=R[4],tor=elltors(E),L=List(),ct=0,first=0);
 if(vecmin(cf)!=1,error("uncertified"));
 if(#C,pts=concat(pts,[C]));
 for(i=1,#pts,for(k=1,7,my(P=ellmul(E,pts[i],k),q=checkpt(P,m,side));ct++;if(#q,listput(L,[i,k,q]))));
 for(i=1,#pts,for(j=i+1,#pts,for(a=1,3,for(b=-3,3,if(b,my(P=elladd(E,ellmul(E,pts[i],a),ellmul(E,pts[j],b)),q=checkpt(P,m,side));ct++;if(#q,listput(L,[i,j,a,b,q])))))));
 print([side,cf,R[1],R[2],R[3],#R[4],tor[1],ct,Vec(L)]);}
'''
    for i,m in [(1,2),(2,3)]:
        if controls:
            d,z,h=controls
            ratio=Fraction(d,z) if i==1 else Fraction(z,d);w=Fraction(h,z) if i==1 else Fraction(h,d)
            p=[m*n*ratio**2,m*n*n*w**3]
            pt='['+','.join(str(q) for q in p)+']'
        else:pt='[]'
        prog+=f'both({i},{pt});\n'
    try:
        r=subprocess.run([GP,'-fq','-s','128M'],input=prog,text=True,capture_output=True,timeout=25)
    except subprocess.TimeoutExpired:
        return dict(FAB=t.get('FAB'),N=n,timeout=True)
    assert not r.stderr,r.stderr
    es=[json.loads(l) for l in r.stdout.splitlines()]
    assert len(es)==2
    lifts=[]
    for side,cf,lo,hi,s,gen,tor,ct,wins in es:
        for win in wins:
            d,z,w,q=win[-1]
            k=Fraction(w,q) *(z if side==1 else d)
            assert Fraction(H(d,z),n)==k**6
            if controls:assert (d,z)==tuple(controls[:2]) or H(d,z)==n*k**6
            else:
                assert 'FAB' in t
                F,A,B=t['FAB']
                from sympy import integer_nthroot
                c,ok=integer_nthroot(t['R']//n,6);assert ok
                lam=Fraction(21*c,k)
                assert F**6==A**6+B**6+lam**6*H(d,z)
            lifts.append([d,z,k.numerator,k.denominator])
    if controls:assert any(q[:2]==controls[:2] for q in lifts)
    zero=any(e[3]==0 and e[6]==1 for e in es)
    return dict(FAB=t.get('FAB'),N=n,curves=es,lifts=lifts,zero=zero)
def main(count):
    seeds=json.loads((ROOT/'root-survivors.json').read_text())[:count]
    controls=[dict(N=H(15473,42459)//43**6,control=[15473,42459,43]),dict(N=H(1,8346)//5**6,control=[1,8346,5]),dict(N=H(1,2),control=[1,2,1])]
    use=seeds+controls
    with ThreadPoolExecutor(max_workers=2) as pool,(ROOT/'points.jsonl').open('w') as out:
        for s in pool.map(one,use):
            out.write(json.dumps(s,separators=(',',':'))+'\n');out.flush()
            print(s.get('FAB'),s.get('zero'),[(x[2],x[3],x[5]) for x in s.get('curves',[])],len(s.get('lifts',[])),s.get('timeout'),flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
