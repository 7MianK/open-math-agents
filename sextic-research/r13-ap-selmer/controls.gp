read("wild.gp");
{control(d,z,t)=
  my(n=((z-d)^6+z^6+(z+d)^6)/t^6);
  if(denominator(n)!=1||gcd(d,z)!=1,error("invalid control"));
  my(g=groupclasses(n,2,rr),h=groupclasses(n,3,6/rr),alpha=2*n*(d/z)^2-n*rr,beta=3*n*(z/d)^2-n*6/rr);
  my(L=select(i->nfeltissquare(nf,alpha/g[i]),[1..#g]),M=select(i->nfeltissquare(nf,beta/h[i]),[1..#h]));
  if(#L!=1||#M!=1,error("missing global point"));my(pair=[L[1]-1,M[1]-1]);
  my(sel=one(n),r=refine(n,sel[6],97),w=wild(n,r[2]));
  if(!setsearch(Set(w[2]),pair),error("control eliminated"));
  print([d,z,t,n,pair,sel[4],#sel[6],#r[2],#w[2]]);
}
control(1,2,1);
control(1,8346,5);
control(15473,42459,43);
control(1,1,1);
control(2948,3955,1);
