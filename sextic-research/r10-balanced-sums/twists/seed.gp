N=208046977573376723867948053995139524954; K=32*N;
ps=[2,3,19,4133,2901853,152165341780302253658069989];
if(vecprod(ps)!=N||!vecmin(vector(#ps,j,isprime(ps[j]))),error("factorization"));
f=x^3+15*x^2+15*x+33;
if(!polisirreducible(f)||poldisc(f)!=-33*96^2,error("splitting group"));
if((x^2+24*x-33)^2+2112*x!=(x+33)*f,error("sextic splitting field"));
E=ellinit([0,15*K,0,15*K^2,33*K^3]); R=ellrankinit(E); B=R[3][1];
r=ellrank(R);print([r[1],r[2],elltors(E)[1],valuation(N,19),B.disc,bnfcertify(B)]);
