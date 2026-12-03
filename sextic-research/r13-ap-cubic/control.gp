{my(d=ctrl[1],w=ctrl[2],a=(2*d^2-x*w^2)/gcd(2*d^2,w^2),v=vector(nP,i,idealval(K,a,PP[i])%3),tests=List());

 if(nfeltnorm(K,a)!=4*(2*d^6+30*d^4*w^2+30*d^2*w^4+3*w^6)/gcd(2*d^2,w^2)^3,error("source norm"));

 forprime(q=5,89,if(gcd(q,6*C*K.disc)>1,next);
my(DD=idealprimedec(K,q));
for(i=1,#DD,my(pr=DD[i]);
if((q^pr.f-1)%3!=0||nfmodpr(K,a,pr)==0,next);

 my(bg=idealstar(K,idealhnf(K,pr),1,3),vraw=vector(#gs,j,ideallog(K,gs[j],bg)[1]%3),target=(ideallog(K,a,bg)[1]-sum(j=1,nP,v[j]*vraw[j]))%3);
listput(tests,[vraw[nP+1],vraw[nP+2],target])));
print(["actual",v,Vec(tests)]);
}
