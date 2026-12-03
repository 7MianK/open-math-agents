\\ Certify the model, rank upper bound, point and cubic constituent.
checkrank() = {
  my(a=9666,b=6049168,E=ellinit([0,a^2*b]),R=ellrankinit(E));
  my(G=[606610786546502208/7742846064409, 696831876894997375920711288/21545220230286290173]);
  if(!ellisoncurve(E,G),error("off curve"));
  if(#R[3]!=1,error("unexpected two-descent constituents"));
  my(f=R[3][1],cert=bnfcertify(f));
  if(cert!=1,error("class group or unit certificate failed"));
  print("cubic=",f.pol," discriminant=",f.disc," class_group=",f.cyc," bnfcertify=",cert);
  my(r=ellrank(R,2,[G]),t=elltors(E));
  print("rank bounds=",r[1..2]," rational torsion=",t," point=",G);
  if(r[1..2]!=[1,1] || t[1]!=1,error("wrong rank or torsion"));
}
iferr(checkrank(),err,print("FAILED ",err);quit(1));
