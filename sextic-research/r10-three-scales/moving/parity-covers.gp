coef(f)={my(v=Vecrev(f),d=denominator(v));[d,d*v]};
covers_for(T) = {
  my(F=factor(T), k=prod(i=1,matsize(F)[1],F[i,1]^(F[i,2]\3)),n=T/k^3,b=-432*n^2);
  setrand(T);
  my(E=ellinit([0,b]),L=ell2cover(E),data=List());
  for(i=1,#L,my(h=L[i][1],a=subst(L[i][2][1],y,1),z=subst(L[i][2][2],y,1));
      if(z^2!=a^3+b*h^3,error("cover identity"));
      listput(data,[coef(h),coef(a),coef(z)]));
  print([T,n,Vec(data)])
};
read("cover-gaps.gp");
start=if(getenv("START"),eval(getenv("START")),1);
stride=if(getenv("STRIDE"),eval(getenv("STRIDE")),1);
forstep(i=start,#ts,stride,iferr(alarm(25,covers_for(ts[i])),e,print([ts[i],0,[]])));
