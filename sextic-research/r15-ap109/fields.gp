read("curve.gp");
z=varhigher("z",x);
for(i=1,2,g=if(i==1,1,-3);d=g*N*elt*Mod(deriv(f),f);rel=rnfdisc(K,z^2-d);ad=K.disc^2*idealnorm(K,rel[1]);ad2=nfdisc(rnfequation(K,z^2-d));if(ad!=abs(ad2),error("field discriminants disagree"));print(["Kummer kernel field",g,factor(ad2),"signs",nfeltsign(K,d)]));
