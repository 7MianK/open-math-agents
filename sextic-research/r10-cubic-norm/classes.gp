f=x^3+735*x^2+36015*x+8506257;K=bnfinit(f,1);Q=75265061888692065153457;C=32*3*19*Q;
if(K.cyc!=[10]||bnfcertify(K)!=1,error("class certification"));
P2=idealprimedec(K,2);P3=idealprimedec(K,3);P19=idealprimedec(K,19);PQ=idealprimedec(K,Q);
if(vector(2,i,idealval(K,1-x,P2[i]))!=[1,4],error("dyadic chart"));
beta(A)={my(z=Mod(1,f),e,g,t); for(i=1,matsize(A)[1],e=(A[i,2]+1)%3-1;if(e,g=nfbasistoalg(K,A[i,1]);z*=g^e));g=lift(z);t=lcm(vector(3,j,denominator(polcoef(g,j-1))));return([t*polcoef(g,0),t*polcoef(g,1),t*polcoef(g,2),t]);};
for(j=1,3,ii=idealmul(K,P2[1],idealpow(K,P2[2],4));ii=idealmul(K,ii,P3[1]);ii=idealmul(K,ii,P19[j]);ii=idealmul(K,ii,PQ[1]);aa=bnfisprincipal(K,idealpow(K,ii,10),4);if(aa[1]!=[0]~,error("unexpected class"));print([lift(nfmodpr(K,x,P19[j])),beta(aa[2])]));
print([-1,beta(bnfunits(K)[1][1])]);
