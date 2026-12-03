traces(p) = {
  if(p<=3 || !isprime(p),error("bad prime"));
  print([p,vector(3,i,ellap(ellinit([0,[ -4,-1,-432 ][i]],p)))]);
};
