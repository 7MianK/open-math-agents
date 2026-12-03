d=50225601;a=19;b=1;N=638948224381713764099158082;A=9*d*a^2;B=6*d*a^4;C=A*d*(a^6+32*b^6);E=ellinit([0,B,0,C,0]);EE=ellinit([0,-2*B,0,B^2-4*C,0]);P=[4*A,-2*d*A];print([P,ellisoncurve(E,P)]);
Q=[652731910596,16391926250781184098];print([Q,ellisoncurve(E,Q),ellorder(E,Q)]);
phi(P)=if(#P==1||!P[1],[0],[P[2]^2/P[1]^2,P[2]*(C-P[1]^2)/P[1]^2]);
Q1=phi(Q);print(ellrank(EE,1,[Q1]));V=ell2cover(EE);
{
for(i=1,#V,my(f=V[i][1],v=hyperellratpoints(f,100000));print([i,Vecrev(f),v]));
}
quit
