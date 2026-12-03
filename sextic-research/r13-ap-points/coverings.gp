{coverpts(n,m,h)=
 my(E=ellinit([0,30*n,0,30*m*n^2,6*m*n^3]),T=ellrankinit(E),G=ell2cover(T),R=ellrank(T,0),out=List(),qct=0);
 for(j=1,#R[4],listput(out,R[4][j]));
 for(j=1,#G,my(q=G[j][1],pts=hyperellratpoints(q,h),U=substpol(simplify(G[j][2][1]*y^2),y^2,q),V=substpol(simplify(G[j][2][2]*y^3),y^2,q));
   qct+=#pts;
   for(i=1,#pts,my(v=pts[i][1],w=pts[i][2]);if(!w,next);
     my(P=[subst(U,x,v)/w^2,subst(V,x,v)/w^3]);
     if(!ellisoncurve(E,P),error("mapped off quotient"));
     if(P[2]<0,P[2]=-P[2]);listput(out,P)));
 my(pts=Set(Vec(out)),L=List());for(i=1,#pts,my(P=pts[i]);listput(L,[numerator(P[1]),denominator(P[1]),numerator(P[2]),denominator(P[2])]));
 [R[1],R[2],#G,qct,Vec(L)];}
