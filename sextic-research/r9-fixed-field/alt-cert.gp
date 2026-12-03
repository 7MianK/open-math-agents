a=132;b=103;q=a^6+32*b^6;
check(N,recip)={
  my(C=32*N,E);
  if(!recip,E=ellinit([0,15*a^2*C,0,15*a^4*C^2,q*C^3]),E=ellinit([0,15*a^4*C,0,15*a^2*q*C^2,q^2*C^3]));
  my(M=ellminimalmodel(E),R=ellrankinit(M),fields=R[3]);
  for(i=1,#fields,my(f=fields[i]);print("field discriminant=",f.disc));
  my(rank=ellrank(R),tors=elltors(M));print("rank=",rank," tors=",tors);
  if(rank[1..2]!=[0,0]||tors[1]!=1,error("unexpected elliptic output"));
}
iferr(check(5743509967899125983113119633,0);check(11965776482854211910043273643,1),E,print(E);quit(1));
quit
