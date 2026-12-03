E=ellinit([0,48,0,279,0]);P=[3,36];T=[0,0];
check()={
  my(v0,u0,t,Q,p,m,v);
  if(elltors(E)!=[2,[2],[[0,0]]] || ellrank(E)[1..2]!=[1,1],error("group data"));
  if(ellmul(E,T,2)!=[0] || !ellisoncurve(E,P),error("unexpected generators"));
  foreach([[2,2,2,1],[3,12,1,1],[7,10,2,2],[223,54,1,152]],a,
    [p,m,v0,u0]=a;
    if(p>3 && ellorder(ellinit(E[1..5],p),P)!=m,error("wrong reduction order"));
    for(j=1,m-1,Q=ellmul(E,P,j);if(valuation(Q[1],p)<0,error("earlier formal point")));
    Q=ellmul(E,P,m);t=-Q[1]/Q[2];v=valuation(t,p);
    if(v!=v0 || valuation(Q[1],p)!=-2*v || lift(Mod(t/p^v,if(p==2,8,if(p==3,9,p))))!=u0,error("bad formal data"));
    print([p,m,v0,u0]));
  my(s=Set(vector(223,i,(i-1)^6%223)),hits=0);
  for(i=1,#s,for(j=1,#s,for(k=1,#s,if((s[i]+s[j]+s[k])%223==0,hits++))));
  if(hits!=1,error("isotropic at 223"));
  print("223: ",#s," sixth residues, only (0,0,0) sums to zero.");
}
iferr(check(),err,print("FAILED ",err);quit(1));
