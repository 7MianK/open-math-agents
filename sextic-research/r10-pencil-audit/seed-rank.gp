u=-11*(t+32);v=121*y;
if(u^3+825*u^2+166375*u-v^2 != -1331*((t+32)*(t^2-11*t-1)+11*y^2),error("curve identity"));
E=ellinit([0,825,0,166375,0]);Emin=ellminimalmodel(E);
if(Emin[1..5]!=[0,0,0,-60500,-4159375],error("minimal model"));
r=ellrank(E);tor=elltors(E);cond=ellglobalred(E)[1];
if(r[1]!=0 || r[2]!=0 || tor!=[2,[2],[[0,0]]] || cond!=12100,error("rank, torsion or conductor"));
print("minimal ",Emin[1..5],", rank ",r,", torsion ",tor,", conductor ",cond);
