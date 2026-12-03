import json,sys
from math import gcd
from pathlib import Path
from collections import Counter
from sympy import factorint,isprime,primerange
from pencil import strong
HERE=Path(__file__).resolve().parent
def main():
    out=[];cnt=Counter()
    for l in (HERE/'net-32-900.txt').read_text().splitlines():
        n,m,r,s,A,B,C,F=map(int,l.split())
        assert F**3+C**3==A**3+B**3
        R=F**6-A**6-B**6-C**6
        if R<=0:cnt['nonpositive']+=1;continue
        fail=strong(R)
        if fail:cnt[fail[0]]+=1;continue
        # Partial factors, and divisibility of the residual by an inert prime detected by congruence.
        factors=factorint(R,limit=2500)
        if any(q%4==3 and e%6==1 for q,e in factors.items() if isprime(q)):
            cnt['inert prime']+=1;continue
        bad=False
        for q,e in factors.items():
            if q%4==3 and e%2 and R%q==0:
                # q may be composite, but its 3 mod4 residue certifies an inert prime to an odd exponent,
                # provided gcd(q,R/q^e)=1. 
                if gcd(q,R//q**e)==1:bad=True;break
        if bad:cnt['inert composite divisor']+=1;continue
        out.append([n,m,r,s,A,B,C,F,R,[[int(q),e,bool(isprime(q))] for q,e in factors.items()]])
    print(cnt,'survive',len(out),flush=True)
    (HERE/'net-candidates.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':main()
