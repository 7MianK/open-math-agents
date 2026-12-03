read("curve.gp");
C=8*N/elt;uu=-30-th;vv=-12/th;
a=-C*uu;bb=C^2*vv;F=ellinit([0,a,0,bb,0],K);Td=ellinit([0,-2*a,0,a^2-4*bb,0],K);
print(["nonintegral j",factor(denominator(nfalgtobasis(K,F.j)))]);
print(["orders at small good completely odd primes"]);
forprime(p=5,120,if((6*D*N)%p!=0,Qp=idealprimedec(K,p);for(i=1,#Qp,if(Qp[i].f==1,print([p,lift(nfmodpr(K,th,Qp[i])),ellcard(ellinit([0,nfmodpr(K,a,Qp[i]),0,nfmodpr(K,bb,Qp[i]),0]))])))));
cc=ellglobalred(F);qq=ellglobalred(Td);print(["bad",factor(idealnorm(K,cc[1])),"Tamagawa",cc[3],qq[3],"real roots",nfeltsign(K,bb),nfeltsign(K,a^2-4*bb)]);
p2=idealprimedec(K,2)[1];red=elllocalred(F,p2);reddual=elllocalred(Td,p2);print(["differential adjustment at 2",idealval(K,reddual[3][1]/red[3][1],p2)]);
