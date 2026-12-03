K=bnfinit(y^3-65,1);if(!bnfcertify(K)||K.index!=1||K.cyc!=[6,3]||K.fu!=[Mod(y-4,y^3-65)],error("unexpected field data"));
coeff(g)=vector(3,i,polcoef(lift(g),i-1,y));
positivegen(I)={my(v=bnfisprincipal(K,I,1));if(v[1]!=[0,0]~,error("nonprincipal ideal"));my(g=nfbasistoalg(K,v[2]));if(nfeltnorm(K,g)<0,g=-g);if(idealhnf(K,g)!=idealhnf(K,I),error("ideal mismatch"));g;};
g1=positivegen(idealpow(K,K.gen[1],6));g2=positivegen(idealpow(K,K.gen[2],6));if(coeff(g1)!=[-1,1,0]||coeff(g2)!=[81,0,0],error("sixth ideal torsion"));
row(F,A,N,fac)=
{
  my(choices=List(),rows=List(),one=idealhnf(K,1));
  if(prod(i=1,#fac,fac[i][1]^fac[i][2])!=N,error("bad factorization"));
  if(!ispower((F^6-65*A^6)/N,6),error("wrong normalization"));
  for(i=1,#fac,
    my(p=fac[i][1],e=fac[i][2],dec=idealprimedec(K,p));
    if(!isprime(p)||e<1||e>5,error("invalid prime or sixth-free exponent"));
    my(Q=select(z->z.f==1&&(p==2||issquare(-nfmodpr(K,y,z))),dec));
    listput(choices,Q);
  );
  forvec(ii=vector(#choices,i,[1,#choices[i]]),
    my(I=one);
    for(i=1,#choices,I=idealmul(K,I,idealpow(K,choices[i][ii[i]],fac[i][2])));
    if(bnfisprincipal(K,I,0)!=[0,0]~,next);
    my(delta=positivegen(I));
    if(nfeltnorm(K,delta)!=N,error("norm identity"));
    listput(rows,[vector(#choices,i,lift(nfmodpr(K,y,choices[i][ii[i]]))),coeff(delta)]);
  );
  print([F,A,N,Vec(rows)]);
};
read("instances.gp");
