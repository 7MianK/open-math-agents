read("legendre.gp");bn=bnfinit(f,1);sp=Vec(cc[4][,1]);su=bnfsunit(bn,sp);sg=concat(concat(apply(v->nfbasistoalg(K,v),su[1]),bn.fu),[-1]);
for(k=1,3,ix=[70,391,449][k];eh=prod(j=1,#sg,if(bittest(ix,j-1),sg[j],1));ep=nfeltnorm(K,eh)/eh;print([ix,nfeltissquare(K,ep),"equals T",nfeltissquare(K,eh/D),"norm fac",factor(nfeltnorm(K,eh))]));
