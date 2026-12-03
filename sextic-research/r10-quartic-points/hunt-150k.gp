read("curves.gp");
run(Q,id,h)={my(V=ell2cover(Q));for(j=1,#V,my(F=V[j][1],L=hyperellratpoints(F,h),J=V[j][2]);print("R ",[id,j,Vecrev(F),#L]);for(k=1,#L,my(u=L[k][1],v=L[k][2]);if(v==0,next);my(pt=subst(subst(J,x,u),y,v));if(!ellisoncurve(Q,pt),error("offcurve"));if(id==1,pt=iso(pt));if(!ellisoncurve(E,pt),error("off target"));print("P ",[id,j,L[k],pt,if(#pt==1||!pt[1],0,core(numerator(pt[1])*denominator(pt[1])))])));};
run(E,0,150000);run(EE,1,150000);quit
