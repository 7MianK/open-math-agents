check_gap(T, expected_rank, expected_b) = {
  my(factors=factor(abs(T)));
  my(cube_root=prod(i=1,matsize(factors)[1],factors[i,1]^(factors[i,2]\3)));
  my(n=T/cube_root^3, E=ellminimalmodel(ellinit([0,-432*n^2])));
  my(rank=ellrank(E,4), torsion=elltors(E));
  if(E[1..5]!=[0,0,0,0,expected_b] || rank[1]!=expected_rank || rank[2]!=expected_rank || torsion[1]!=1,
     error("unexpected Mordell-Weil data"));
  print("T=",T," b=",E.a6," rank bounds ",[rank[1],rank[2]]," rational torsion order ",torsion[1])
};
check_gap(-8192667132,1,-621479580886602828);
check_gap(500756828292,2,-19735210565220492);
check_gap(1380615462918,1,-17649065337484105861803);
