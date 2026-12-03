"""Class-group-free check of the Hilbert symbol using canonical residual polynomials."""
from sympy import Poly, Rational, resultant
from audit import T,f,U,V,gamma,factors,values,good
from control import Residues
alpha=-121*T*T-3438*T-767
root=-3*T*T-87*T-93
def field_element(s):
    w=Poly(s,T).rem(Poly(f,T));h=int(w.clear_denoms()[0]);c=[int(h*w.nth(i)) for i in range(3)]
    norm=Rational(resultant(f,w.as_expr(),T))
    return c+[h,int(norm.p),int(norm.q)]
if __name__=='__main__':
    a=field_element(alpha);assert a[4:]==[(23*103)**2,1]
    for interval,m in Poly(f,T).intervals(eps=Rational(1,100000)):
        lo,hi=interval;assert m==1 and Poly(alpha,T).count_roots(lo,hi)==0 and alpha.subs(T,(lo+hi)/2)>0
    assert len(Poly(f,T).intervals())==3
    assert factors(2)==[((0,1),3)]
    assert values(field_element(alpha-root**2),2)==[9] and values(field_element(root),2)==[0]
    print('dyadic near-square valuation 9 > 6; three positive real embeddings')
    negative=[]
    for p in [3,5,19,3391,740945129,22713910537]:
        fs=factors(p);assert values(a,p)==[0]*len(fs)
        gv=values(gamma,p);uv=values(U,p);tv=values(V,p);n=0;bits=[]
        for i,(m,e) in enumerate(fs):
            F=Residues(p,m);b=F.char(F.elt(a));bits.append(int(b))
            if b:
                assert p>3 and gv[i]==0
                n+=min(0,uv[i],tv[i])
        print(p,bits,(-1)**(n%2))
        if n%2:negative.append(p)
    for p in (23,103):
        ex=values(a,p);mask=sum((v%2)<<i for i,v in enumerate(ex))
        _,allowed,_,_=good(p)
        signs={(m&mask).bit_count()%2 for m in allowed}
        assert len(signs)==1
        n=signs.pop();print(p,ex,(-1)**n)
        if n:negative.append(p)
    assert sorted(negative)==[5,23,103]
    print('negative rational places',sorted(negative))
