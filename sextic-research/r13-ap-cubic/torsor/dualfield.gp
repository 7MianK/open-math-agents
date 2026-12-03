A=73049655516952833754622306;B=-724258581982766946131745;D=10173;q=-740945129;
if(A^2-D*B^2!=q^3,error("norm class"));
f=x^3-3*q*x-2*A;print("poly disc ",factor(poldisc(f)));
k=nfinit(f);print("field disc ",k.disc," index ",k.index," polred ",polredbest(f));
