D=177818775;
print([isprime(2370917),D==3*5^2*2370917]);
for(i=1,2,d=[740772,19514543643600][i];E=ellminimalmodel(ellinit([0,0,0,0,-16*d^2*D]));r=ellrank(E);t=elltors(E);print([d,E[1..5],r,t]);if(r[2]!=0 || t[1]>2,error("unexpected non-torsion or nonzero Y")));
