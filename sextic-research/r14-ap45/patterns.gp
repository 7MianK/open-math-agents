f=x^3-x^2-2716798806*x-54668111641344;K=nfinit(f);C=3^2*5^2*17^2*22713910537;
testpat(p)={my(S=idealprimedec(K,p),l=#S,T=if(p==3,4,2),m=p^T,out=List());if(vecmax(apply(P->P.e,S))!=1,error("ramified"));for(ch=1,2,for(t=0,if(ch==1,m-1,m/p-1),my(a=if(ch==1,t-x,1-p*t*x),v=vector(l,j,idealval(K,a,S[j])));for(k=0,3^l-1,my(w=vector(l,j,(k\3^(j-1))%3));if(sum(j=1,l,w[j]*S[j].f)%3!=valuation(C,p)%3,next);if(prod(j=1,l,v[j]>=T||v[j]%3==w[j]),listput(out,w)))));return(Set(Vec(out)));};
for(j=1,4,p=[2,3,5,17][j];print([p,testpat(p)]));
