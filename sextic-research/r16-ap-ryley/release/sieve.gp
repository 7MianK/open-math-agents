read("common.gp");F=f;
sieve(p)={
  my(m=subst(hyperellcharpoly(Mod(1,p)*F),x,1),Pp=[Mod(1,p)*x,Mod(81,p)],E,g,rows=List(),remaining=List());
  if(m%19||m%361==0,error("unexpected group order"));
  f=Mod(1,p)*F;g=Jmul(Pp,m/19);
  if(g[1]==1,error("P is zero in 19-primary quotient"));
  E=vector(19,j,Jmul(g,j-1));
  if(p==13,listput(remaining,0));
  for(i=0,p-1,for(j=0,p-1,
    if(subst(f,x,i)!=Mod(j,p)^2,next);
    my(image=Jmul([Mod(1,p)*(x-i),Mod(j,p)],m/19));
    my(a=select(t->E[t]==image,[1..19]));if(#a!=1,error("nonunique discrete logarithm"));
    listput(rows,[i,j,a[1]-1]);if(p==13||i==2,listput(remaining,a[1]-1))
  ));
  print(["sieve",p,"order",m,"finite point logarithms",Vec(rows)]);
  f=F;return(Set(Vec(remaining)))
};
if(subst(hyperellcharpoly(Mod(1,5)*F),x,1)!=32,error("19-torsion check"));
v7=sieve(7);v13=sieve(13);if(setintersect(v7,v13)!=[],error("unresolved disks"));
print(["allowed mod 19 at 7",v7,"at 13",v13]);
