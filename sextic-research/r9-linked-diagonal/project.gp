S=2451910157011021615957946; D=2438846590886845507798417;
a=[S,D,-1];
{for(i=1,3, j=(i%3)+1;h=(j%3)+1;b=-4*a[i]^4*a[j]*a[h];E=ellminimalmodel(ellinit([0,b]));print([i,b,ellrootno(E),elltors(E),E[5],factor(abs(b))]));}
