read("source.gp");
E=ellinit(curve);TT=vector(5,i,ellmul(E,T,i-1));
shape(P)={my(xs=vector(5,i,elladd(E,P,TT[i])[1]));xs=vecsort(xs);xs=vector(5,i,xs[i]-xs[1]);xs=xs/gcd(xs);if(xs[1]!=0||gcd(xs)!=1||denominator(xs)!=1,error("shape"));return(xs);};
go(lim)={for(n=1,lim,my(V=digits(n,3),i=1,sign=1);V=concat(vector(10-#V),V);my(P=[0],mx=0);for(j=1,10,if(V[j],if(mx==0 && V[j]==2,sign=0);mx++;P=elladd(E,P,ellmul(E,G[j],if(V[j]==2,-1,1)))));if(!sign,next);my(h=shape(P));print([n,h]););};
go(3^10-1);
