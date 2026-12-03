read("second-base.gp");
for(k=3,#Srat,p=Srat[k];ww=select(pr->idealval(K,elt,pr)==0,idealprimedec(K,p));vv=apply(v->sum(j=1,#ww,(idealval(K,v,ww[j])%2)*2^(j-1)),G);r=sum(j=1,#ww,(ww[j].e%2)*2^(j-1));tgt=sum(j=1,#ww,(min(0,min(idealval(K,u,ww[j]),idealval(K,t,ww[j])))%2)*2^(j-1));print(["val",p,vv,Set([tgt,bitxor(tgt,r)])]));
