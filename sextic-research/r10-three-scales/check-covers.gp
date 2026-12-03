E=ellinit([0,-19735210565220492]); L=ell2cover(E);
verify(C)={my(f=C[1],a=subst(C[2][1],y,1),b=subst(C[2][2],y,1));if(b^2!=a^3+E.a6*f^3,error("map"));for(i=1,2,my(p=[31,877][i]);if((poldisc(f)*pollead(f)*polresultant(a,f))%p==0,error("bad cover reduction")));print([Vecrev(f),Vecrev(a),Vecrev(b)])};
if(#L!=2,error("unexpected 2-cover count"));
for(i=1,#L,verify(L[i]));
