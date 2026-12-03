B=bnfinit(y^2+4097,1);
if(B.cyc!=[16,2] || !bnfcertify(B),error("field certificate"));
N=877^6-4097*42^6; ps=[37,733,853,19666241317]; P=vector(#ps,k,idealprimedec(B,ps[k]));
{for(mask=0,7,my(I=idealhnf(B,1));for(i=1,#ps,I=idealmul(B,I,P[i][1+bittest(mask,i-1)]));my(A=idealpow(B,I,4),g=bnfisprincipal(B,A,1));if(g[1]!=[0,0]~,error("fourth power not principal"));my(z=lift(nfbasistoalg(B,g[2])),a=polcoef(z,0,y),b=polcoef(z,1,y));if(a^2+4097*b^2!=N^4||idealhnf(B,z)!=A,error("bad generator"));print([a,b]));}
