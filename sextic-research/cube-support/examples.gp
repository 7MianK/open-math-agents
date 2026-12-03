S=[2,73,4861];
checkShape(b,want) = {
  my(K=sum(i=1,4,b[i]^6), f=factor(K), t=List());
  if(gcd(b)!=1 || f!=want,error("shape factorization failed ",b));
  for(i=1,matsize(f)[1],
    if(!isprime(f[i,1]),error("factor is not prime"));
    if(f[i,2]%3 && !setsearch(S,f[i,1]),listput(t,f[i,1])));
  if(#t>=2,error("shape not excluded"));
  print(b," K=",K," primes=",Vec(f[,1])," exponents=",Vec(f[,2])," outside=",Vec(t));
}
iferr(checkShape([6,10,16,51],[73,1;241289201,1]);checkShape([1,1,3,3],[2,2;5,1;73,1]);checkShape([34,39,53,54],[2,1;4861,1;5351041,1]),err,print("FAILED ",err);quit(1));
