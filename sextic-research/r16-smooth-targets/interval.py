"""Cover every primitive integer RHS up to the stated bound, of any factorization."""
from math import gcd
import sys,time
from search import Engine,PS
def run(bound):
    t=time.monotonic();E=Engine(bound)
    y=[{r for r in range(p**6) if gcd(r,p)==1 and pow(r,6,p**6) in E.unit[i]} for i,p in enumerate(PS)]
    cnt=0;hits=[]
    for r in sorted(y[0]):
        for F in range(r,bound+1,7**6):
            if F%3**6 not in y[1] or F%2**6 not in y[2] or F%13==0 or F%19==0:continue
            cnt+=1
            for x in E.solve(F**6):
                hits.append((F,x));print("FOUND",F,x,flush=True)
    print("bound",bound,"RHS after preliminary modular sieve",cnt)
    print("stage counts",dict(E.stats),"complete hits",hits,"seconds",round(time.monotonic()-t,2))
if __name__=='__main__':run(int(sys.argv[1]))
