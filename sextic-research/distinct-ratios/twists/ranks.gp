ps=[1657,2151771492814298437800505981738994544673,20157575398844519330833484640895734415537];
for(i=1,#ps,if(!isprime(ps[i]),error("composite factor")));
addprimes(ps);
ds=[2151771492814298437800505981738994544673,33401102435885368531191084049964231926544809];
if(ds[1]!=ps[2] || ds[2]!=ps[1]*ps[3],error("factorization mismatch"));
for(i=1,#ds,d=ds[i]; for(j=1,2, if(j==1,E=ellinit([0,-d,0,d^2,0]),E=ellinit([0,2*d,0,-3*d^2,0])); r=ellrank(E);print([d,j,r,elltors(E)])))
quit
