D=1353944613517386575159482173383512681;
E=ellinit([0,D^3]); T=ellrankinit(E); print("fields=",apply(K->K.pol,T[3])); print("cert=",apply(K->bnfcertify(bnfinit(K.pol)),T[3])); print("rank=",ellrank(T));
