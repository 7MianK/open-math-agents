read("check-ideals.gp");
if(K.zk!=[1,x],error("unexpected integral basis"));

residue_row(q,j,source_index) = {
  my(P=idealprimedec(K,q)[j], H=idealhnf(K,P), B=idealstar(K,H,2));
  my(r=(-H[1,2])%q, g=lift(znprimroot(q)), orientation=ideallog(K,g,B)[1]%3);
  if((r^2-S)%q || !orientation,error("invalid residue basis"));
  my(omitted=if(source_index,2*source_index-2+j,0));
  my(logs=vector(#cube_basis,i,if(i==omitted,-1,(ideallog(K,cube_basis[i],B)[1]*orientation)%3)));
  if(source_index,
    print(["bad",q,j,r,g,source_index,logs]),
    print(["good",q,j,r,g,0,logs])
  )
};
good_primes=[7,19,31,271];
for(i=1,#good_primes,for(j=1,2,residue_row(good_primes[i],j,0)));
for(j=1,2,residue_row(13,j,1));
for(j=1,2,residue_row(61,j,4));
