read("curves.gp");
V=ell2cover(E);for(i=1,#V,my(Q=V[i][1],P=V[i][2]);print([Vecrev(Q),Vecrev(simplify(substpol(P[1]*y^2,y^2,Q))),Vecrev(simplify(P[2]*y^3))]));quit
