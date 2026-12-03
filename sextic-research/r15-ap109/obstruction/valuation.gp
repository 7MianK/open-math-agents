read("setup.gp");
for(k=3,#Srat,p=Srat[k];if(!planted&&!setsearch([5,3391,740945129],p),next);ww=select(pr->idealval(K,elt,pr)==0,idealprimedec(K,p));if(!#ww,next);vv=apply(v->sum(j=1,#ww,(idealval(K,v,ww[j])%2)*2^(j-1)),G);r=sum(j=1,#ww,(ww[j].e%2)*2^(j-1));tgt=sum(j=1,#ww,(min(0,min(idealval(K,u,ww[j]),idealval(K,t,ww[j])))%2)*2^(j-1));print(["val",p,vv,Set([tgt,bitxor(tgt,r)])]));
