\\ The only locally soluble orientation of the additional MathWorld identity.
checkrank()={
  my(S=10824753654794,D=S-1,E=ellinit([0,D^3*S^2]),M=ellminimalmodel(E,&change));
  my(r=ellrank(M,3),t=elltors(M));
  print("minimal_model=",M[1..5]);print("change=",change);
  print("rank=",r," torsion=",t);
  if(r[1]!=0 || r[2]!=0 || t[1]!=1,error("unexpected rank or torsion"));
  \\ Planted nonintegral solution on another S-D=1 curve verifies map sign and scale.
  my(s=365,d=364,u=1/3,v=1/3,x=-d*s*u^2,y=d^2*s*v^3);
  if(s*u^6+d*v^6!=1 || y^2!=x^3+d^3*s^2,error("planted diagonal sextic"));
  print("planted rational ellipse projection verified");
}
iferr(checkrank(),err,print("FAILED ",err);quit(1));
