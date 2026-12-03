one(n)={my(E=ellinit([0,n^3]),T=ellrankinit(E),R=ellrank(T),C=apply(K->bnfcertify(bnfinit(K.pol)),T[3]));if(vecmin(C)!=1||R[2]!=1,error("rank certificate"));print([n,R,C,elltors(E)])};
one(2);
one(2387799467146);
A=ellinit([0,-1,0,1,0]);print([ellrank(A),elltors(A),ellcard(A,5),ellcard(A,7)]);
