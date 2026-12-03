curve(n,h)={my(q=(3*n*h^3-1)/2);[q^3-3*q^2+1,-q^3+3*q^2+6*q+2,3*q*(1+2*q),3*h*(q+1)^2]}
normv(v)={my(g=v[1]);for(j=2,4,g=gcd(g,v[j]));[v[1]/g,v[2]/g,v[3]/g,v[4]/g]}
ch(n,p,q)={my(a= sum(i=1,3,p[i]*q[i]^2)-n*p[4]*q[4]^2,b=sum(i=1,3,p[i]^2*q[i])-n*p[4]^2*q[4]);normv(a*p-b*q)}
src(n,h,k)={my(q=curve(n,k));ch(n,curve(n,h),[q[3],q[2],q[1],q[4]])}
arcv(P)={my(s=if(P,Mod(1,P)*x,x),n=1-65*s^6,H=1,K=1/3,al=310988/366795,be=-252343016/313609725,anchor=src(n,H,K),var=src(n,H+al*s,K+be*s),a=ch(n,[1,-s^2,-4*s^2,1],anchor));ch(n,a,var)}
details(p)={my(v=arcv(p));print("prime=",p," degrees ",vector(4,i,poldegree(v[i])));for(i=1,4,print("sqf ",i," ",factorff(v[i],p)[,2]~));}
