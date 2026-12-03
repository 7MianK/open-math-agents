read("tangent.gp");
Srat=[2,3,5,19,3391,740945129,22713910537];Sall=concat(apply(p->idealprimedec(K,p),Srat));if(!bnfcertify(bn)||bnfsunit(bn,Sall)[5][1]!=1,error("class/S class"));
fu=bnfunits(bn,Sall);G=apply(v->nffactorback(K,v),fu[1]);hd=denominator(concat(Vec(lift(u)),Vec(lift(t))));if(vecprod(apply(p->setsearch(Srat,p)>0,Vec(factor(hd)[,1])))!=1,error("foreign denominator"));print(["denominator",factor(hd)]);
mask(a)={my(v=bnfisunit(bn,a,fu));if(#v!=#G,error("nonunit"));return(sum(j=1,#v,2^(j-1)*(v[j]%2)))};
print(["base",#G,apply(a->mask(a),concat([-1],Srat))]);
