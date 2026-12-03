"""Independent checks for the selected joint curve and its Planted point."""
from fractions import Fraction as F
from pathlib import Path
from math import prod
import json,sys
from sympy import primerange,factorint
from short import ROOT,seeds
from triage import gp
sys.path.insert(0,str(ROOT.parent/'r9-fixed-field'))
from places import polys,kth,sqr_at
def main():
    d,a,b=541977,7,8;i=3;N,ps,es=seeds[i]
    F0,A0,B0,Nraw=json.loads((ROOT.parent/'two-linear'/'five-million.json').read_text())['rows'][i]
    assert N==Nraw==4290108527655447713747049 and prod(p**e for p,e in zip(ps,es))==N
    assert F0==A0+B0 and F0**6-A0**6-B0**6==42**6*N
    X,Y=F(1,4),F(5,8);T=X**3+Y**3;k=F(1,512)
    assert X+Y==F(a,b) and T*T+2==d*k*k
    w6=(1+X**6+Y**6)/N
    assert w6.numerator==37*2503 and w6.denominator%37 and w6.denominator%2503
    cert={int(k):v for k,v in json.loads((ROOT/'everywhere-541977-7-8-3.json').read_text()).items()}
    bn=b**6
    terms=[2,3,d,a,b,a**6+32*bn,a**12-11*a**6*bn-bn**2,2*a**6+bn]
    bad=set(ps)|{int(p) for t in terms for p in factorint(abs(t))}
    assert set(cert)==bad|set(primerange(2,3845))
    assert gp(f'P={sorted(bad)};print(sum(j=1,#P,isprime(P[j])));\n',30)==[len(bad)]
    for p,w in cert.items():
        if w[0]=='zero':
            r=w[1];f,g=polys(d,a,b,r,1);der=6*r*(r**4+10*a*a*r*r+5*a**4)
            assert f%p==0 and (der*g)%p and kth(g,1,p,2)
        else:assert sqr_at(d,a,b,N,*w,p)
    certrows=[json.loads(t) for t in (ROOT/'case9.txt').read_text().splitlines()]
    assert len(certrows)==5 and not (ROOT/'case9.err').read_text()
    assert all(r[2]==[1,1,0,0] and all(x[1] for x in r[1]) and r[3]==1 for r in certrows[:2])
    assert certrows[2][1:]==[1,0] and certrows[3]==[2,2,0,1,2]
    points=json.loads((ROOT/'seed3-points.txt').read_text());assert points[:3]==[30,11,4594] and points[-1]==[]
    assert not (ROOT/'seed3-points.err').read_text()
    out=dict(seed_index=i,original_seed=[F0,A0,B0],N=N,N_factors=ps,d=d,s=[a,b],planted=[2,5,8],
             scaled_XY=[str(X),str(Y)],T=str(T),k=str(k),planted_W6=str(w6),local_places=len(cert),bad_primes=sorted(bad),
             reciprocal_models_and_ranks=certrows[:2],quartic_planted=certrows[2][0],quartic_rank_torsion=certrows[3],
             cyclic_jacobian=certrows[4][0],cyclic_root_number=certrows[4][1],cyclic_torsion_order=certrows[4][2],
             cyclic_rank_status='unknown; 96 MB PARI 2-descent exceeded its stack',
             checked_elliptic_coefficients='nP+j(0,0) for 0<=n<=60 and j in {0,1}, modulo sign',
             lifted_quartic_points=points[0],positive_pairs=points[1],largest_c_numerator_digits=points[2],
             actual_sextic_witnesses=[])
    (ROOT/'candidate.json').write_text(json.dumps(out,indent=2)+'\n')
    print(N,len(cert),certrows[3],points[:3])
if __name__=='__main__':main()
