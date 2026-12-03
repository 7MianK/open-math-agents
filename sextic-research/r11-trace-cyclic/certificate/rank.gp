P=x^3-116299*x-3488970;
if(polisirreducible(P)!=1 || poldisc(P)!=77222536^2,error("cubic"));
E=ellinit([0,15,0,15,33]); m=ellminimalmodel(E);
r=ellrank(E); t=elltors(E);print("minimal model ",m[1..5]," torsion ",t," rank bounds ",r[1..2]," points ",r[4]);
if(t[1]!=1 || r[1]!=1 || r[2]!=1,error("elliptic group"));
for(i=1,2,p=[19,6121][i];Ep=ellinit([0,15,0,15,33],p);print("p=",p," structure=",ellgroup(Ep)," ord P=",ellorder(Ep,[1,8])));
