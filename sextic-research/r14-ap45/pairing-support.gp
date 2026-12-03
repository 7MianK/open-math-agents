P=[2,3,3391,740945129,22713910537]; D=10173;
A=73049655516952833754622306;B=-724258581982766946131745;
testloc(K,u,p)={my(S=idealprimedec(K,p));vector(#S,i,[S[i].e,S[i].f,idealval(K,u,S[i]),nfislocalpower(K,S[i],u,3)]);};
K=nfinit(x^2-D);u=Mod(A+B*x,K.pol);for(i=1,#P,print(["real",P[i],testloc(K,u,P[i])]));
K=nfinit(x^2+3391);u=Mod(559+3*x,K.pol);v=Mod(-415+x,K.pol);for(i=1,#P,print(["imag",P[i],testloc(K,u,P[i]),testloc(K,v,P[i])]));
