n=16829761372931924273;
{for(m=2,3,ttheta=if(m==2,rr,6/rr);catg=groupclasses(n,m,ttheta);h=catg[if(m==2,2,3)];F=factor(n);
 for(j=1,matsize(F)[1],p=F[j,1];P=idealprimedec(nf,p);vals=vector(#P,k,idealval(nf,h,P[k])%2);j0=select(k->vals[k]==0,vector(#P,k,k));
 if(#j0!=1,error("not unique"));my(R=lift(nfmodpr(nf,ttheta/m,P[j0[1]])));
 print([m,p,vector(#P,k,P[k].f),vals,R]));)}
