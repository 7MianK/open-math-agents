read("common.gp");
q='q;U=q^3-3*q^2+1;V=-q^3+3*q^2+6*q+2;W=3*q*(1+2*q);
if(U^3+V^3+W^3!=9*(q+1)^6*(2*q+1)||U+V!=3*(2*q+1),error("Ryley cubic identity"));
if(-U*V!=(q+1)*(q^2-4*q-2)*U||subst(f,x,-9/(q+1))!=-81^2*U*V/(q+1)^6,error("hyperelliptic transformation"));
if(subst(q^3-3*q^2+1,q,-1/2)!=1/8||subst(-q^3+3*q^2+6*q+2,q,-1/2)!=-1/8,error("degenerate point"));
for(k=1,4,my(N0=[1,7,794,20450][k],h0=[3,7/4,-1/7,8/11][k],q0=(3*N0*h0^3-1)/2,P0=apply(w->subst(w,q,q0)/(3*h0*(q0+1)^2),[U,V,W]));if(vecsum(apply(v->v^3,P0))!=N0,error("rational control")));
print(["polynomial identities",1,"rational controls",4]);
