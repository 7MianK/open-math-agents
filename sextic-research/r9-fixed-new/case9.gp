default(realprecision,80);
N=4290108527655447713747049;a=7;b=8;q=a^6+32*b^6;d=541977;K=32*N;
cert(V)={my(E=ellminimalmodel(ellinit(V)),T=ellrankinit(E),fields=vector(#T[3],i,[T[3][i].disc,bnfcertify(bnfinit(T[3][i].pol,1))]),r=ellrank(T));print([E[1..5],fields,[r[1],r[2],r[3],#r[4]],elltors(E)[1]]);};
cert([0,15*a^2*K,0,15*a^4*K^2,q*K^3]);
cert([0,15*a^4*K,0,15*a^2*q*K^2,q^2*K^3]);
A=9*d*a^2;B=6*d*a^4;C=A*d*q;E=ellinit([0,B,0,C,0]);P=[9*A,4*d*A*(-3)];print([P,ellisoncurve(E,P),ellorder(E,P)]); U=ellrankinit(E);if(prod(i=1,#U[3],bnfcertify(bnfinit(U[3][i].pol,1)))!=1,error("field certification"));rp=ellrank(U,0,[P]);print([rp[1],rp[2],rp[3],#rp[4],elltors(E)[1]]);
V=ellfromeqn(K*y^3-(x^3+15*a^2*x^2+15*a^4*x+q));E=ellminimalmodel(ellinit(V));print([E[1..5],ellrootno(E),elltors(E)[1]]);
quit
