fs=[x^4+20*x^3+30*x^2+6*x-45,9*x^4+120*x^3+180*x^2+24*x-220];
for(i=1,2,my(f=fs[i],p=polgalois(f));if(p[1]!=24,error("quartic group"));print([i,p,nfdisc(f),factor(poldisc(f))]));
for(i=1,2,my(d=if(i==1,-3391,10173),K=bnfinit(x^2-d,1));if(bnfcertify(K)!=1,error("class certificate"));print([d,K.cyc]));
for(i=1,2,my(E=if(i==1,ellinit([0,30,0,60,12]),ellinit([0,30,0,90,18])));if(E.disc%11==0||denominator(E.j)!=3391||ellap(E,11)!=[-5,3][i],error("old elliptic comparison"));print([E.j,ellap(E,11),E.disc]));
