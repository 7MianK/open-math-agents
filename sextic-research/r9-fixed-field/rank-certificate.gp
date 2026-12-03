check(d,a,b,pts,classes,rr)={
  my(A=9*d*a^2,B=6*d*a^4,C=A*d*(a^6+32*b^6));
  my(E=ellinit([0,B,0,C,0]),M=ellminimalmodel(E,&v),R=ellrankinit(M));
  my(flds=vector(#R[3],j,[R[3][j].disc,bnfcertify(bnfinit(R[3][j].pol))]));
  if(sum(j=1,#flds,flds[j][2]!=1),error("uncertified field"));
  if(elltors(E)[1..2]!=[2,[2]],error("torsion"));
  if(sum(j=1,#pts,!ellisoncurve(E,pts[j])),error("off curve"));
  my(evals=concat(vector(#pts,j,core(numerator(pts[j][1])*denominator(pts[j][1]))),core(C)));
  if(evals!=classes,error("square classes"));
  my(rows=ellrank(R,0,vector(#pts,j,ellchangepoint(pts[j],v))));
  if(rows[1..2]!=[rr,rr],error("rank"));
  print([d,a,b]," ranks ",rows[1..2]," 2-Selmer fields [discriminant, certified] ",flds," x classes ",evals);
}
check(1,7,6,[[8673,-2810052]],[177,1610641],1);
check(2,330,7,[[4147783200,4849763406364800],[62784222234135521012784/279444390625,20713979082590942143344806124474048/147721290994140625]],[2,11,80716748297798],2);
check(2,420,137,[[33034780800,40490026084569600]],[2,1232831129762],1);
quit
