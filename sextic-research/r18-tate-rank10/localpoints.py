"""Test actual smooth p-adic lifts at each small prime for all retained shapes."""
import sys,json,math
from pathlib import Path
from collections import Counter
def prime(p):
    return all(p%j for j in range(2,math.isqrt(p)+1))
def test(h,p,S,w6,w5):
    r=[x%p for x in h]
    for t in range(p):
        a,b,c,d,e=[(v+t)%p for v in r]
        s=(w6[a]+w6[b]+w6[c]+w6[d]+w6[e])%p
        if s in S:return True
        if s==0 and (w5[a]+w5[b]+w5[c]+w5[d]+w5[e])%p:return True
    return False
def valid_large(h,p):
    if pow(5,(p-1)//math.gcd(6,p-1),p)==1:return True
    for t in range(10000):
        v=sum(pow(t+x,6,p) for x in h)%p
        if v and pow(v,(p-1)//math.gcd(6,p-1),p)==1:return True
    return False
def main(fp):
    bad=[];cnt=0;ps=[]
    for p in range(11,501):
        if not prime(p):continue
        S={pow(i,6,p) for i in range(1,p)}
        if 5 in S:continue
        ps.append((p,S,[pow(i,6,p) for i in range(p)],[pow(i,5,p) for i in range(p)]))
    for line in open(fp):
        ix,h=json.loads(line)
        if sum(h)%5==0 and sum(t*t for t in h)%5 in (2,3):continue
        cnt+=1
        for p,S,a,b in ps:
            if not test(h,p,S,a,b):bad.append([ix,p])
    print('five-adically soluble shapes',cnt,'primes <=500 requiring explicit points',len(ps),'failures',len(bad),Counter(p for _,p in bad))
    Path('small-no-point.json').write_text(json.dumps(bad,separators=(',',':')))
if __name__=='__main__':main(sys.argv[1])
