{my(P3=idealprimedec(K,3)[1],fi=select(j->PP[j].p==3,[1..#PP]),bid=idealstar(K,idealhnf(K,27),1,3),mat=vector(#gs),plane=List(),sextic=List(),m,n,num,val);

for(i=1,#gs,vv=if(#fi && i==fi[1],E,0);
g3=if(vv,matconcat([gs[i],Mat([x,-vv])]~),gs[i]);
mat[i]=Vec(ideallog(K,g3,bid)%3));

for(m=0,80,for(n=0,80,if(m%3||n%3,
 num=m^3+30*m^2*n+60*m*n^2+12*n^3;
val=valuation(num,3);

 if((val-valuation(C,3))%3==0&&setsearch([1,8],lift(Mod(num/3^val,9)/Mod(C/3^valuation(C,3),9))),
  listput(plane,Vec(ideallog(K,nfbasistoalg(K,nfeltdiv(K,m-n*x,x^val)),bid)%3)));

 num=2*m^6+30*m^4*n^2+30*m^2*n^4+3*n^6;
val=valuation(num,3);

 if((val-valuation(N,3))%6==0&&lift(Mod(num/3^val,9)/Mod(N/3^valuation(N,3),9))==1,
  for(delta=1,2,listput(sextic,Vec(ideallog(K,nfbasistoalg(K,nfeltdiv(K,2*m^2-n^2*x,delta*x^val)),bid)%3))));
)));

 print(["three",mat,Set(Vec(plane)),Set(Vec(sextic))]);
}
goodAP(q,issix)={my(cv=if(issix,6,3),pv=if(issix,N,C),ss=Set(vector(q,j,lift(Mod(j-1,q)^cv))),pole=if(issix,setsearch(ss,lift(Mod(2,q)/pv)),setsearch(ss,lift(1/Mod(pv,q)))),ts=List(),vv=List(),DD=idealprimedec(K,q),test,z,pp,bd,rho);
for(m=0,if(issix,(q-1)/2,q-1),test=if(issix,2*m^6+30*m^4+30*m^2+3,subst(f,x,m));
if(setsearch(ss,lift(Mod(test,q)/pv)),listput(ts,if(issix,2*m*m,m))));
ts=Vec(ts);
for(i=1,#DD,pp=DD[i];
if((q^pp.f-1)%3==0,bd=idealstar(K,idealhnf(K,pp),1,3);
rho=nfmodpr(K,x,pp);
listput(vv,[ideallog(K,rat(q),bd)[1]%3,vector(#gs,j,ideallog(K,gs[j],bd)[1]%3),vector(#ts,j,if(ts[j]==rho,-1,ideallog(K,ts[j]-x,bd)[1]%3))])));
print(["good",q,issix,ts,pole,Vec(vv)])};
forprime(q=5,79,if(gcd(q,6*C*K.disc)==1,goodAP(q,0);goodAP(q,1)));
