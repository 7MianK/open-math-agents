read("setup.gp");
s23=idealprimedec(K,23);s103=idealprimedec(K,103);iii=idealmul(K,s23[2],idealmul(K,s103[1],s103[2]));pp=bnfisprincipal(bn,iii);if(pp[1]!=[0]~,error("nonprincipal ramified ideal"));a0=nfbasistoalg(K,pp[2]);
v=bnfisprincipal(bn,idealpow(K,bn.gen[1],2));a1=nfbasistoalg(K,v[2]);base=concat(concat([-1],bn.fu),[a1]);
wanted(aa)={if(vecmin(nfeltsign(K,aa))<0,return(0));for(k=1,#Srat,my(p=Srat[k],ws=idealprimedec(K,p));for(j=1,#ws,my(pr=ws[j],v=idealval(K,aa,pr),pi=nfbasistoalg(K,pr[2]),want=(p==5)||(p==3391&&pr.e==2)||(p==740945129&&!idealval(K,elt,pr)),unit=aa/pi^v);if((v%2)||((if(p==2,nfislocalpower(K,pr,unit,2),issquare(nfmodpr(K,unit,pr))))==want),return(0))));return(1)};
for(i=0,15,aa=a0*prod(k=1,4,if(bittest(i,k-1),base[k],1));if(wanted(aa),print(["explicit reciprocity class",i,Vec(lift(aa)),factor(nfeltnorm(K,aa))])));
