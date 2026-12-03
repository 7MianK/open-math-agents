M = ellinit([0,-27,0,432,-1728]);
E = ellminimalmodel(M,&v);
if(E[1..5] != [1,-1,0,12,8] || v != [2,8,1,0], error("unexpected model"));
r=ellrank(E);
if(r[2]!=0,error("positive or uncertain rank"));
print("minimal model = ",E[1..5],"; change from the displayed model = ",v);
print("2-descent bounds and independent points = ",r);
[W,s]=msfromell(E,1);
L=mseval(W,s,[oo,0]);
if(L != 1/3,error("unexpected modular symbol"));
print("exact plus modular symbol {infinity,0} = ",L);
t=elltors(M);
if(t[1]!=3 || t[3]!=[[12,36]],error("unexpected torsion"));
print("torsion on displayed model = ",t);
print("cardinalities at 5,7 = ",[ellcard(E,5),ellcard(E,7)]);
D=ellinit(ellfromeqn(x^3+y^3-3*x*y-1));
if(ellminimalmodel(D)[1..5]!=E[1..5],error("plane cubic has wrong Jacobian"));
print("Jacobian from the original plane cubic = ",D[1..5]);
{for(i=0,2,
  my(d=2^i,N=ellinit([0,-432*d^2]),r=ellrank(N),t=elltors(N),W,s,L);
  [W,s]=msfromell(ellminimalmodel(N),1); L=mseval(W,s,[oo,0]);
  if(r[2]!=0 || L==0 || t[1]!=[3,2,1][i+1],error("cube class rank/torsion failed"));
  if(d==1 && t[3]!=[[12,36]],error("unexpected triple-order generator"));
  if(d==2 && t[3]!=[[12,0]],error("unexpected double-order generator"));
  print("dyadic cube class, rank bounds, torsion, modular symbol = ",[d,r,t,L]);
);}
quit
