E(n,m)=ellinit([0,30*n,0,30*m*n^2,6*m*n^3]);
pol=z^3+30*z^2+60*z+12;
rr=Mod(z,pol);
nf=nfinit(pol);
startstate=getrand();
{groupclasses(n,m,theta)=
  if(m==2,setrand(startstate));
  my(T=ellrankinit(E(n,m)), cert=vector(#T[3],i,bnfcertify(T[3][i])),C=ell2cover(T));
  if(cert!=[1]||T[3][1].disc!=366228,error("cubic field"));
  my(G=[Mod(1,pol)]);
  for(i=1,#C,my(H=C[i][1],A=substpol(simplify(C[i][2][1]*y^2),y^2,H),V=A-n*theta*H);
    my(h=polcoef(V,0),e=polcoef(V,1)/(2*h),f=(polcoef(V,2)/h-e^2)/2);
    if(V!=h*(1+e*x+f*x^2)^2,error("Kummer polynomial identity"));
    G=concat(G,vector(#G,j,G[j]*h)));
  G;
}
{one(n)=
  my(G=groupclasses(n,2,rr),H=groupclasses(n,3,6/rr),factorN=factor(n),pairs=List(),pp=List(),rs=List(),live=List());
  my(totpos=vector(#G,i,vecmin(nfeltsign(nf,G[i]))==1));
  for(i=1,#G,if(totpos[i],for(j=1,#H,
    if(nfeltissquare(nf, (-3/rr)*G[i]*H[j]),listput(pairs,[i-1,j-1])))));
  my(s=Vec(pairs),start=#s);
  for(k=1,matsize(factorN)[1],
    my(p=factorN[k,1],e=factorN[k,2]);
    if(poldisc(pol)*6%p==0 || #s==0,next);
    if(!isprime(p),error("not prime"));
    my(P=idealprimedec(nf,p),perm=List());
    for(i=1,#P,
      if(P[i].f!=1,next);
      my(rt=nfmodpr(nf,rr,P[i]));
      if(issquare(2*rt),listput(perm,i)));
    my(good=vector(#G,i,0));
    for(i=1,#G,if(totpos[i],
      my(u=vector(#P,h,idealval(nf,G[i],P[h])%2));
      for(j=1,#perm,
        if(u==vector(#P,h,if(h==perm[j],0,e%2)),good[i]=1;break))));
    my(s2=select(w->good[w[1]+1],s));
    if(#s2<#s,listput(pp,[p,#s2]));s=s2);
  [n,#G,#H,start,Vec(pp),s,Vec(pairs)];
}
