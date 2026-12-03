read("setup.gp");

localdata(p)={
  my(ps=idealprimedec(K,p), w=apply(pr->nfmodprinit(K,pr),ps));
  my(ff=apply(pr->pr.f,ps), rr=apply(v->nfmodpr(K,th,v),w));
  my(gg=apply(v->nfmodpr(K,elt,v),w), uu=apply(v->nfmodpr(K,u,v),w));
  my(tt=apply(v->nfmodpr(K,t,v),w));
  my(sgn=apply(g->sum(j=1,#w,2^(j-1)*(1-issquare(nfmodpr(K,g,w[j])))),G));
  my(rats=sum(j=1,#w,2^(j-1)*(ff[j]%2)),allow=[],gp0=lift(znprimroot(p)));
  for(dir=0,p,
    my(d=if(dir==p,1,dir),z=if(dir==p,0,1),hs=vector(#w),ok=1,gauge=0,values=[0]);
    for(j=1,#w,
      my(g=(2*d^2-z^2*rr[j])/gg[j],h);
      if(!issquare(g,&h),ok=0;break);
      hs[j]=h
    );
    if(!ok,next);
    for(k=0,gcd(p-1,3)-1,
      my(gaugeunit=lift(Mod(gp0,p)^k));
      if(vecmin(vector(#w,j,hs[j]==0||(hs[j]/gaugeunit)^((p^ff[j]-1)/gcd(3,p^ff[j]-1))==1)),
        gauge=1;break
      )
    );
    if(!gauge,next);
    for(j=1,#w,
      my(a=uu[j]*2*d-2*rr[j]*tt[j]*z);
      my(l0=a-2*gg[j]*hs[j],l1=a+2*gg[j]*hs[j]);
      my(bit0,bit1,flip=1-issquare(2*rr[j]));
      if(!l0&&!l1,error("both reductions vanish"));
      if(l0,bit0=1-issquare(l0);bit1=bitxor(bit0,flip),bit1=1-issquare(l1);bit0=bitxor(bit1,flip));
      values=Set(concat(apply(v->v+bit0*2^(j-1),values),apply(v->v+bit1*2^(j-1),values)))
    );
    if(!planted,print(["dir",p,d,z,values]));
    allow=Set(concat(allow,values))
  );
  allow=Set(concat(allow,apply(v->bitxor(v,rats),allow)));
  return([p,ff,sgn,allow])
};
if(planted,forprime(p=5,300,if(!setsearch(Srat,p),print(["good",localdata(p)]))),print(["good",localdata(23)]);print(["good",localdata(103)]));
