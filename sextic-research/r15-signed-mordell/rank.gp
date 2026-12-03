E=ellinit([0,9,0,96,256]);
print([E.disc,ellglobalred(E)[1],ellrank(E),elltors(E)]);
print([ellcard(E,5),ellcard(E,7),ellorder(E,[0,16])]);
K=bnfinit(x^3+69*x+22);
print([K.disc,K.cyc,bnfcertify(K)]);
