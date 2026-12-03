\\ Direct-quotient ranks for the 28 locally soluble balanced residuals.
certify(A,B,p) = {
  my(F = A+B, N = (F^6-A^6-B^6)/42^6, k = 32*N);
  my(E, T, r);
  if(denominator(N)!=1 || !isprime(p) || 66%p==0 || valuation(N,p)%2==0,
    error("invalid odd-valuation prime witness")
  );
  E = ellinit([0,15*k,0,15*k^2,33*k^3]);
  T = ellrankinit(E);
  if(#T[3]!=1 || T[3][1].disc!=-1188 || bnfcertify(T[3][1])!=1,
    error("cubic field certification failed")
  );
  r = ellrank(T);
  if(r[2]>=2, error("insufficient rank bound"));
  print([A,B,N,p,r[1],r[2]])
};
certify(3012957,143061184,19);
certify(4062717,143061184,19);
certify(9442737,143061184,19);
certify(49294931,112580928,19);
certify(94571712,182238301,1549);
certify(132083136,155414329,19);
certify(111927744,329064253,2399);
certify(176355851,461941056,173);
certify(255534912,466713583,3967);
certify(403889017,569343168,3433);
certify(589778496,636128143,5407);
certify(384118848,969780707,3697);
certify(567383616,963662959,8191);
certify(94571712,1486730413,2027);
certify(556466112,1071664741,9109);
certify(413512128,1281079961,173);
certify(192829248,1526966371,4133);
certify(4825251,4284305984,569);
certify(169408,14837538933,173);
certify(6154947,39883952192,5297);
certify(5000211,41239268672,19);
certify(4058343,45455808832,19);
certify(5599449,51042724544,6779);
certify(289413,53843711936,397);
certify(5269941,79564606912,461);
certify(6255549,81401813696,19);
certify(7222203,91205269568,9907);
certify(1361,3331842268608,173);
