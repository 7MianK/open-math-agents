coeff(g)=vector(3,i,polcoef(lift(g),i-1,y));

positivegen(K,I)=
{
  my(v=bnfisprincipal(K,I,1),g);
  if(v[1]!=vector(#K.cyc,i,0)~,error("nonprincipal ideal"));
  g=nfbasistoalg(K,v[2]);
  if(nfeltnorm(K,g)<0,g=-g);
  if(idealhnf(K,g)!=idealhnf(K,I),error("generated ideal differs"));
  g;
};

powerred(K,I,k)=idealred(K,idealpow(K,I,k));

classes(D,N)=
{
  my(K=bnfinit(y^3-D,1),fac=factor(N),h=K.cyc,l=#h);
  my(cl=vector(l,i,gcd(6,h[i])),one=idealhnf(K,1));
  my(choices=List(),rows=List(),gg,I,a,J,delta);
  if(!bnfcertify(K)||K.index!=1||#K.fu!=1,error("field certificate"));
  if(nfeltnorm(K,K.fu[1])!=1,error("fundamental unit norm"));
  gg=vector(l,i,positivegen(K,idealpow(K,powerred(K,K.gen[i],h[i]/cl[i]),6)));
  if(prod(i=1,matsize(fac)[1],fac[i,1])!=N,error("N not squarefree"));
  for(i=1,matsize(fac)[1],
    my(p=fac[i,1],dec=idealprimedec(K,p));
    if(!isprime(p),error("unproved norm prime"));
    my(Q=select(z->z.f==1&&(p==2||issquare(-nfmodpr(K,y,z))),dec));
    listput(choices,Q);
  );
  forvec(ii=vector(#choices,i,[1,#choices[i]]),
    I=one;
    for(i=1,#choices,I=idealmul(K,I,choices[i][ii[i]]));
    a=bnfisprincipal(K,I,0);
    if(vector(l,i,a[i]%cl[i])!=vector(l),next);
    J=one;
    for(i=1,l,
      my(b=0);
      while((a[i]+6*b)%h[i],b++);
      J=idealmul(K,J,powerred(K,K.gen[i],b));
    );
    J=idealred(K,J);
    delta=positivegen(K,idealmul(K,I,idealpow(K,J,6)));
    if(nfeltnorm(K,delta)!=N*idealnorm(K,J)^6,error("generator norm"));
    listput(rows,[vector(#choices,i,lift(nfmodpr(K,y,choices[i][ii[i]]))),coeff(delta)]);
  );
  print([D,N,h,cl,vector(l,i,coeff(gg[i])),coeff(K.fu[1]),Vec(rows)]);
};

classes(65,136012174915681);
classes(4097,454963015536878521);
classes(65,6^6+65);
classes(4097,6^6+4097);
