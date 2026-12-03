from transfer import ROOT,readcat,seeds,sec,norm,actual,iterate
from tangent_sweep import candidate
from fractions import Fraction
from collections import Counter
from math import gcd,isqrt,lcm
import json
def notation(P):
    assert actual(P);return tuple(isqrt(w) for w in P)
def test(K,L,c,r,N):
    cf=K,L,-1;S=norm((1,-1,c*c));Q=sec(S,S,cf)
    assert Q==norm((K-2*L,2*K-L,(K+L)*c*c))
    xs={0:S,1:Q};j1=lambda P:sec(P,Q,cf);j0=lambda P:sec(P,S,cf)
    for i in range(1,N):xs[i+1]=j0(j1(xs[i]))
    for i in range(1,N+1):xs[-i]=j1(j0(xs[1-i]))
    for i,P in xs.items():
        assert sum(k*x**3 for k,x in zip(cf,P))==0
        assert all(v==0 or v>0 for v in [gcd(*P)]) and gcd(*P)==1
        if i<N:assert j1(j0(xs[i+1]))==P
    return xs
def run():
    cert=[json.loads(l) for l in (ROOT/'certificate.jsonl').read_text().splitlines()]
    cnt=Counter();example=[];wins=[]
    for row in cert:
        a,b,c=row['abc'];K,L=row['K'],row['L']
        # Explicit tangent for every catalogue choice. Longer independent iterations are
        # tested on all remaining curves, directly validating the good-reduction orbit.
        if 'local' in row:qs={1:norm((K-2*L,2*K-L,(K+L)*c*c))}
        else:qs=test(K,L,c,row,3)
        for i,P in qs.items():
            assert K*P[0]**3+L*P[1]**3==P[2]**3
            cnt['examined']+=1
            if all(x>0 for x in P):
                cnt['positive']+=1
                if len(example)<6:example.append([row['abc'],i,[str(v) for v in P]])
            if actual(P):wins.append([row['abc'],i,notation(P)])
        if 'orbit' in row:
            for p,h,good,remaining in row['orbit']:
                pts=list(iterate((1,-1,c*c),(K,L,-1),p))
                assert len(pts)==len(set(pts))==h
                for j,P in qs.items():assert norm(P,p)==pts[j%h]
    controls=[]
    for m,n in [(2,1),(5,3),(7,5),(9,7),(17,11)]:
        val=candidate(m,n)
        assert 0<val<1
        c=val.denominator;L=val.numerator*c**5;K=L+c**6
        P=test(K,L,c,None,1)[1]
        assert actual(P)
        u,v,f=notation(P)
        assert K*u**6+L*v**6==f**6
        rr=Fraction(m*m-n*n,2*m*n);ss=Fraction(m*m+n*n,2*m*n)
        assert Fraction(u,f)==rr/c and Fraction(v,f)==ss/c
        controls.append([m,n,val.numerator,c,u,v,f])
    d=dict(checked=cnt,examples=example,witnesses=wins,controls=controls)
    (ROOT/'exact.json').write_text(json.dumps(d,indent=2)+'\n')
    print(dict(cnt),'actual witnesses',len(wins),'controls',controls)
if __name__=='__main__':run()
