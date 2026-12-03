read("wild.gp");
{directions(n,s,primes)=
  my(G=groupclasses(n,2,rr),ans=List());
  for(k=1,#primes,my(p=primes[k]);if(n*6*poldisc(pol)%p==0,next);
    my(P=idealprimedec(nf,p),M=vector(#P,i,nfmodprinit(nf,P[i])),roots=vector(#P,i,nfmodpr(nf,rr,M[i])));
    my(six=Set(vector(p,i,lift(Mod(i,p)^6))), masks=vector(#s,i,localmask(G[s[i][1]+1],p,P,M)));
    my(v=vector(#s,i,List()), pole=vector(#s,i,0));
    if(setsearch(six,lift(Mod(2/n,p))),for(i=1,#s,if(masks[i]==vector(#P,j,0),pole[i]=1)));
    for(t=0,(p-1)/2,my(h=2*t^6+30*t^4+30*t^2+3);
      if(setsearch(six,lift(Mod(h/n,p))),my(mask=goodcandidate(n,t,p,roots,P,M));
        for(i=1,#s,if(mask==masks[i],listput(v[i],lift(Mod(2*t^2,p)))))));
    listput(ans,[p,vector(#s,i,[s[i],pole[i],Set(Vec(v[i]))])]));
  Vec(ans);
}
