"""A binary-form invariant pins down the geometric automorphisms of the branch divisor."""
from certify import *
from itertools import combinations
def trans(f,g,r,p,fact,inv):
    m=len(f)-1;n=len(g)-1
    out=[0]*(m+n-2*r+1)
    for j in range(r+1):
        choose=(-1 if j%2 else 1)*fact[r]*inv[j]*inv[r-j]%p
        for u in range(m-r+1):
            i=r-j+u
            a=f[i]*fact[i]*fact[m-i]*inv[u]*inv[m-r-u]%p
            if not a:continue
            for v in range(n-r+1):
                l=j+v
                b=g[l]*fact[l]*fact[n-l]*inv[v]*inv[n-r-v]%p
                out[u+v]=(out[u+v]+choose*a*b)%p
    return out
def main():
    v=arc();p=4093;C=fmpz_mod_poly_ctx(p)
    def red(z):return C([int(c)%p for c in z.numer().coeffs()])*pow(int(z.denom()),-1,p)
    bs=[red(v[0]),red(v[1]//s),red(v[2]//s),red(v[3])]
    def double(c):
        n=c.degree();return [int(c[j//2]) if j%2==0 else 0 for j in range(2*n+1)]
    a=double(bs[0]*bs[3]);b=double(bs[1]*bs[2])
    assert len(a)==2041 and len(b)==2045
    fac=[1]
    for i in range(1,2045):fac.append(fac[-1]*i%p)
    inv=[pow(x,-1,p) for x in fac]
    c=trans(a,b,2040,p,fac,inv);d=trans(a,b,2039,p,fac,inv)
    q=trans(c,d,4,p,fac,inv)
    print('Quartic, sextic, quadratic covariants mod',p,c,d,q)
    assert q[0]==q[2]==0 and q[1]
    assert a[0] and a[2] and a[4] and a[-1] and a[-3] and a[-5]
    r=a[-3]*a[0]*pow(a[-1]*a[2],-1,p)%p
    rr=a[-5]*a[0]*pow(a[-1]*a[4],-1,p)%p
    print('Inversion forces conflicting values for fourth power of scale',r*r%p,rr)
    assert r*r%p!=rr
if __name__=='__main__':main()
