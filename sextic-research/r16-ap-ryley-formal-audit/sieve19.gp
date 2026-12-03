read("../r16-ap-ryley/hyper.gp");
F=f;
mulJ(PP,n)={my(R=[1,0]);while(n,if(n%2,R=Jadd(R,PP));PP=Jadd(PP,PP);n=n\2);R};
sieve(p)={my(m=subst(hyperellcharpoly(F*Mod(1,p)),x,1),Pp=[Mod(1,p)*x,Mod(81,p)],g,E,rows=List());if(m%19||m%361==0,error("unexpected order"));f=Mod(1,p)*F;g=mulJ(Pp,m/19);if(g[1]==1,error("P vanishes"));E=vector(19,j,mulJ(g,j-1));for(i=0,p-1,for(j=0,p-1,if(subst(f,x,i)!=Mod(j,p)^2,next);my(A=mulJ([Mod(1,p)*(x-i),Mod(j,p)],m/19),z=select(t->E[t]==A,[1..19]));if(#z!=1,error("one index expected"));listput(rows,[i,j,z[1]-1])));print(["sieve19",p,m,Vec(rows)]);f=F};
sieve(7);sieve(13);
