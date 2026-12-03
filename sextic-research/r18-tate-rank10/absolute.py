"""Find every p>5 at which the reduced polynomial can be a square or cube."""
import math,json,sys
from collections import Counter
from pathlib import Path
def defects(h):
    U=3600
    f=[5]+[math.comb(6,i)*sum(x**i for x in h) for i in range(1,7)]
    F=[1]+[f[i]*U**i//5 for i in range(1,7)]
    assert F[1]%2==F[1]%3==0
    a=F[1]//2;b=(F[2]-a*a)//2;c=(F[3]-2*a*b)//2
    assert F[2]==a*a+2*b and F[3]==2*c+2*a*b
    d=F[1]//3;e=(F[2]-3*d*d)//3
    assert F[2]==3*d*d+3*e
    sq=math.gcd(F[4]-b*b-2*a*c,F[5]-2*b*c,F[6]-c*c)
    cu=math.gcd(F[3]-d**3-6*d*e,F[4]-3*(d*d*e+e*e),F[5]-3*d*e*e,F[6]-e**3)
    assert sq and cu
    for p in [2,3,5]:
        while sq%p==0:sq//=p
        while cu%p==0:cu//=p
    return sq,cu
if __name__=='__main__':
    counts=Counter();out=[]
    indices=[]
    for line in open(sys.argv[1]):
        n,h=json.loads(line)
        if sum(h)%5==0 and sum(x*x for x in h)%5 in (2,3):continue
        a,b=defects(h);counts[a,b]+=1
        if a*b!=1:out.append([n,a,b])
        indices.append(n)
    print('five-adically soluble',len(indices),'with any potential exceptional primes',len(out))
    print('distinct defect pairs',len(counts),'most frequent',counts.most_common(15))
    Path('exceptional.json').write_text(json.dumps(out,separators=(',',':')))
