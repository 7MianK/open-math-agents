read("parity-gaps.gp");
rank_test(T) = {
  my(F=factor(T), scale=prod(i=1,matsize(F)[1],F[i,1]^(F[i,2]\3)), n=T/scale^3);
  setrand(T);
  my(E=ellminimalmodel(ellinit([0,-432*n^2])),r=ellrank(E),tor=elltors(E)[1]);
  print([T,r[1],r[2],tor])
};
start=if(getenv("START"),eval(getenv("START")),1);
stride=if(getenv("STRIDE"),eval(getenv("STRIDE")),1);
forstep(i=start,#ts,stride,iferr(alarm(15,rank_test(ts[i])),e,print([ts[i],-1,-1,-1])));
