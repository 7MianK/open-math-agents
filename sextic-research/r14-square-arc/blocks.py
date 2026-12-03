from certify import *
from sympy import primerange
def main():
    v=arc();b=[v[0],v[1]//s,v[2]//s,v[3]]
    bc=[([int(c) for c in a.numer().coeffs()],int(a.denom())) for a in b]
    rem=[set(range(f.degree()+1)) for f in b]
    for p in primerange(71,3300):
        p=int(p)
        if any(d%p==0 for c,d in bc):continue
        C=fmpz_mod_poly_ctx(p);changes=[]
        for i,(coeff,den) in enumerate(bc):
            if len(rem[i])==2:continue
            z=C([x%p for x in coeff])
            if z.degree()!=b[i].degree() or z.gcd(z.derivative()).degree()!=0:continue
            ff=z.factor()[1];ds=sorted(f.degree() for f,e in ff)
            bits=1
            for d in ds:bits|=bits<<d
            prev=len(rem[i]);rem[i]={j for j in rem[i] if bits>>j&1}
            if len(rem[i])<prev:changes.append((i,ds,len(rem[i])))
        if changes:print('p',p,'degree signatures and remaining possibilities',changes,flush=True)
        if all(len(r)==2 for r in rem):break
    print('final rational factor degrees possibilities',[[i for i in sorted(r) if i<=b[j].degree()//2] for j,r in enumerate(rem)])
if __name__=='__main__':main()
