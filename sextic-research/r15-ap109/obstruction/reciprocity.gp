read("field.gp");if(planted,error("this reciprocity class belongs to row 45"));
G=[];read("localdata.gp");
alpha=-121*th^2-3438*th-767;
if(nfeltnorm(K,alpha)!=(23*103)^2||vecmin(nfeltsign(K,alpha))!=1,error("bad norm or sign"));
if(denominator(nfalgtobasis(K,alpha))!=1,error("nonintegral reciprocity class"));
denu=denominator(concat(Vec(lift(u)),Vec(lift(t))));if(!vecmin(apply(p->setsearch(Srat,p)>0,Vec(factor(denu)[,1]))),error("foreign denominator"));
pr2=idealprimedec(K,2)[1];nearroot=-3*th^2-87*th-93;
if(idealval(K,alpha-nearroot^2,pr2)!=9||pr2.e!=3,error("dyadic Hensel certificate"));
parity=0;
{for(k=1,#Srat,
  my(p=Srat[k],ps=idealprimedec(K,p),bits=[],loc=0);
  if(!isprime(p),error("bad prime"));
  for(j=1,#ps,
    my(pr=ps[j],nonsquare=if(p==2,!nfislocalpower(K,pr,alpha,2),!issquare(nfmodpr(K,alpha,pr))));
    if(idealval(K,alpha,pr)!=0,error("ramified outside norm"));
    bits=concat(bits,nonsquare);
    if(nonsquare,
      if(p==2||idealval(K,2*elt*th,pr)!=0,error("valuation lemma unavailable"));
      loc=bitxor(loc,min(0,min(idealval(K,u,pr),idealval(K,t,pr)))%2)
    )
  );
  print(["bad prime",p,"unramified nonsquares",bits,"Hilbert symbol",(-1)^loc]); parity=bitxor(parity,loc)
)}
{for(k=1,2,
  my(p=[23,103][k],ps=idealprimedec(K,p),v=apply(pr->idealval(K,alpha,pr),ps));
  my(mask=sum(j=1,#ps,2^(j-1)*(v[j]%2)),dat=localdata(p),signs=Set(apply(v->hammingweight(bitand(v,mask))%2,dat[4])));
  if(#signs!=1,error("nonconstant local symbol"));
  print(["ramified prime",p,"valuations",v,"Hilbert symbol",(-1)^signs[1]]);
  parity=bitxor(parity,signs[1])
)}
if(parity!=1,error("no obstruction"));print(["product",-1]);
