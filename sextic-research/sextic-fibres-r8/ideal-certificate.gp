d=48817442;N=1893023381729205238385594419931;B=bnfinit(x^2+d);print([bnfcertify(B),B.cyc]);
PP=[83,4523,5042562596339473050421259]; print([prod(j=1,#PP,PP[j])==N,vector(#PP,j,isprime(PP[j]))]); for(j=1,#PP,p=PP[j];V=idealprimedec(B,p);print([p,#V,Vec(bnfisprincipal(B,V[1],0)),Vec(bnfisprincipal(B,V[2],0))]))
