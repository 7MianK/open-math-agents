S=2451910157011021615957946;K=bnfinit(x^2-S,1);ps=[13,17,29,61,277,7537,6060928669];
emit(id,A)={my(t,z,arr=List(),k);for(i=1,matsize(A)[1],k=A[i,2]%3;if(k==2,k=-1);if(k,z=lift(nfbasistoalg(K,A[i,1]));t=denominator(z);listput(arr,[t*polcoef(z,0),t*polcoef(z,1),t,k])));print([id,Vec(arr)])};
for(i=1,#ps,pr=idealprimedec(K,ps[i])[1];emit(ps[i],bnfisprincipal(K,idealpow(K,pr,4),4)[2]));
emit(1,bnfunits(K)[1][1]);
