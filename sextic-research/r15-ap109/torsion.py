"""Good degree-one reductions of the new cubic-field Mordell quotient."""
from math import gcd
from sympy import primerange
N=16829761372931924273
D=10173

def f(x):return x**3+30*x*x+60*x+12
def g(x):return 11551489899071508*x*x+343943789306256911*x+615647778528778658
def gp(x):return 3*x*x+60*x+60

def run():
    bound=0
    for p in primerange(5,350):
        if (D*N)%p==0:continue
        for r in range(p):
            if f(r)%p:continue
            c=g(r)*pow(gp(r),-1,p)%p
            b=3391**2*N*c**3%p
            n=1+sum(1+(0 if not (v:=(i**3+b)%p) else 1 if pow(v,(p-1)//2,p)==1 else -1) for i in range(p))
            old=bound;bound=gcd(n,bound)
            if old!=bound:print(p,r,b,n,bound)
            if bound==1:return
    print('gcd of orders:',bound)
if __name__=='__main__':run()
