read("curves.gp");
V=ell2cover(E);if(#V!=3,error("unexpected Selmer rank"));
map(t,L)={my(xx=L[1],yy=L[2]);if(t[1]!=0&&subst(t[1],x,xx)!=yy^2,error("not on cover"));subst(subst(t[2],x,xx),y,yy)};
pp=map(V[2],[39505/42,30131997713/252]);if(pp!=P,error("planted representative"));
{
for(j=1,2,
 my(p=[5,67][j],F=ellinit([0,B,0,C,0],p),H=List([[0]]),L=List([[0]]),ok=List(),cls=vector(8),rep=vector(3),orig=List(),sech=Set(vector(p,k,Mod(k-1,p)^6)));
 for(x0=0,p-1,my(x=Mod(x0,p));for(y0=0,p-1,my(y=Mod(y0,p));if(y^2==x*(x^2+B*x+C),listput(L,[x,y]),next)));L=Set(Vec(L));
 for(i=1,#L,listput(H,ellmul(F,L[i],2)));H=Set(Vec(H));
 for(i=1,3,for(v=0,p-1,my(t=Mod(v,p),v2=subst(V[i][1],x,t),w=0);if(!v2 || !issquare(v2,&w),next);rep[i]=map(V[i],[t,w]);break));
 for(i=1,8,my(z=[0]);for(k=1,3,if(bittest(i-1,k-1),z=elladd(F,z,rep[k])));cls[i]=Set(vector(#H,k,elladd(F,H[k],z))));
 for(i=1,#L,my(pt=L[i],u,ft);if(#pt==1,ft=Mod(1,p),u=pt[1]/A;if(!issquare(u),next);ft=(a^2+u)*(a^4+14*a^2*u+u^2)+32*b^6);if(setsearch(sech,ft/(32*N)),listput(ok,pt)));
 ok=Set(Vec(ok));if(p==5,my(mask=select(k->#setintersect(cls[k+1],ok),[0..7]));if(mask!=[1,2,4,7],error("p=5"));print([p,#L,#H,#ok,mask]),
 for(i=1,#L,if(setsearch(ok,elladd(F,P,ellmul(F,L[i],2))),listput(orig,L[i])));orig=Set(Vec(orig));
 my(total=fold((x,y)->setunion(x,y),cls));if(#L!=80||#ok!=5||#orig!=8||#total!=40||#setintersect(total,orig),error("p=67"));print([p,#L,#H,#ok,#orig,#total]));
);
}
p=75265061888692065153457;if(!isprime(p)||valuation(N,p)!=1,error("bad prime cert"));f=(a^2+x^2)*(a^4+14*a^2*x^2+x^4)+32*b^6;rr=Vec(polrootsmod(f,p));ff=Mod(1,p)*f;lin=gcd(ff,lift(Mod(x,ff)^p)-x);if(poldegree(lin)!=#rr,error("missing roots"));
r3=Vec(polrootsmod(x*(x^2+B*x+C),p));if(#r3!=3,error("not split"));
kup(P)={if(#P==1,return(0));my(v=0,xx=P[1]);for(i=1,3,my(t=xx-r3[i]);if(!t,t=prod(j=1,3,if(j==i,1,r3[i]-r3[j])));if(kronecker(lift(t),p)==-1,v+=2^(i-1)));v};
{
my(re=vector(3),ac=List());
for(i=1,3,for(k=0,1000,my(xx=Mod(k,p),vv=subst(V[i][1],x,xx),yy=0);if(!vv||!issquare(vv,&yy),next);re[i]=kup(map(V[i],[xx,yy]));break));
for(i=1,#rr,my(c=rr[i],yy=0,g=d*(a^2*(a^2+3*c^2)^2+32*b^6));if(!issquare(g,&yy),next);listput(ac,kup([A*c^2,A*c*yy])));
ac=Set(Vec(ac));my(ms=List());for(i=0,7,my(h=0);for(j=1,3,if(bittest(i,j-1),h=bitxor(h,re[j])));if(setsearch(ac,h),listput(ms,i)));if(Vec(ms)!=[0,2],error("large prime"));print([p,#rr,Vec(ms)]);
}
nctrl=2^6+5^6+8^6;fc=(a^2+9)*(a^4+14*a^2*9+81)+32*b^6;if(nctrl!=277833||fc!=32*nctrl||P[1]!=A*9||!ellisoncurve(E,P),error("failed planted positive control"));print(["positive control",nctrl,P]);
quit
