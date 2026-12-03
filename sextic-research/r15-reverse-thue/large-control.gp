q=2;p=200017;k=7153;F=9*p;A=8*p;N=F^6-q*A^6;
if(!isprime(p)||p%3!=1||Mod(q,p)^((p-1)/3)==1||valuation(N,p)!=6,error("inert prime"));
T=thueinit(x^3-q,1);vsol=thue(T,N/p^6);s=apply(z->p^2*z,vsol);if(!setsearch(Set(s),[F^2,A^2]),error("large planted sixth"));print([q,F,A,N,s]);
