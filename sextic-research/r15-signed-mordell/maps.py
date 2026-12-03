from sympy import symbols,cancel,factor,factor_list,degree
t=symbols('t');q=1-t*t;P=(q,q);S=(0,q*t)
def add(P,Q):
    if P is None:return Q
    x,y=P;z,w=Q
    m=cancel(3*x*x/(2*y) if P==Q else (y-w)/(x-z));a=cancel(m*m-x-z)
    return a,cancel(m*(x-a)-y)
if __name__=='__main__':
 c=None
 for n in range(1,9):
    c=add(c,P);x,y=add(c,S);f=cancel(-x/q);a,b=f.as_numer_denom();s,ls=factor_list(a*b)
    red=s
    for h,k in ls:
        if k%2:red*=h
    print(n,degree(red,t),str(factor(red))[:190],flush=True)
