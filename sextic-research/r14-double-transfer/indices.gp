Q0=[1,-1,1];Q1=[x,x+1,1];cf=[x+2,1-x,-1-2*x];
{pn(P)=my(g=gcd(gcd(P[1],P[2]),P[3]));if(!g,error("zero vector"));P=apply(u->u/g,P);P=P*denominator(P);g=content(P);if(!g,error("zero primitive"));P=apply(u->u/g,P);P;}
{sec(P,Q)=if(P[1]*Q[3]==Q[1]*P[3]&&P[2]*Q[3]==Q[2]*P[3],my(aa=vector(3,i,cf[i]*P[i]^2),v=[aa[2],-aa[1],0],f=sum(i=1,3,cf[i]*v[i]^3),d=sum(i=1,3,cf[i]*P[i]*v[i]^2));return(pn(f*P-3*d*v)));
 my(h=sum(i=1,3,cf[i]*P[i]^2*Q[i]),t=sum(i=1,3,cf[i]*P[i]*Q[i]^2));pn(t*P-h*Q);}
{row(j,P)=if(sum(i=1,3,cf[i]*P[i]^3),error("off curve"));print([j,vector(3,i,Vec(Vecrev(P[i])))]);}
{go(M)=my(P=Q0,Q=Q0);row(0,Q0);for(j=1,M,P=sec(Q0,sec(Q1,P));Q=sec(Q1,sec(Q0,Q));row(j,P);row(-j,Q));}
go(12)
