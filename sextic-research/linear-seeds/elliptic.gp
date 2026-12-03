print([ellrank(ellinit([0,-1,0,1,0])),elltors(ellinit([0,-1,0,1,0]))]);
D=[913197376704821671513,2147077,4407949081];
for(i=1,#D,d=D[i];E=ellinit([0,-d,0,d^2,0]);F=ellinit([0,2*d,0,-3*d^2,0]);print([d,ellrank(F),elltors(E)]))
