{for(i=1,3,my(q=[2,65,4097][i],A=[8,1,1][i],F=[9,3,5][i],N=F^6-q*A^6,T=thueinit(x^3-q,1),s=thue(T,N));if(!setsearch(Set(s),[F^2,A^2]),error("lost planted sixth"));print([q,F,A,N,s]));}
