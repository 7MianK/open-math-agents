f=x^3+735*x^2+36015*x+8506257;K=bnfinit(f,1);Q=75265061888692065153457;C=32*3*19*Q;
if(K.cyc!=[10] || bnfcertify(K)!=1,error("class-group certificate failed"));
pp2=idealprimedec(K,2);pp3=idealprimedec(K,3);pp19=idealprimedec(K,19);ppQ=idealprimedec(K,Q);
beta(A)={my(z=Mod(1,f),e,g,t);for(i=1,matsize(A)[1],e=(A[i,2]+1)%3-1;if(e,g=nfbasistoalg(K,A[i,1]);z*=g^e));g=lift(z);t=lcm(vector(3,j,denominator(polcoef(g,j-1))));return([t*polcoef(g,0),t*polcoef(g,1),t*polcoef(g,2),t]);};
gen(idl)={my(a=bnfisprincipal(K,idealpow(K,idl,10),4));if(a[1]!=[0]~,error("class"));return(beta(a[2]))};
for(j=1,3,ii=idealpow(K,pp2[2],2);ii=idealmul(K,ii,pp3[1]);ii=idealmul(K,ii,pp19[j]);ii=idealmul(K,ii,ppQ[1]);print([lift(nfmodpr(K,x,pp19[j])),gen(ii)]));
ii=idealmul(K,pp2[1],idealpow(K,pp2[2],2));print([-2,gen(ii)]);print([-1,beta(bnfunits(K)[1][1])]);
