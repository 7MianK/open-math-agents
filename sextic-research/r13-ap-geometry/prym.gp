{calc(p,k)=my(a=ffprimroot(ffgen(ffinit(p,k),'a)),q=p^k,v=1,s=0,c=1);
for(j=0,q-2,my(z=2*v^3+30*v^2+30*v+3,h=if(z==0,1,if(z^((q-1)/3)==1,3,0)));
s-=c*h;v*=a;c=-c);return(s)}
p=7;ss=vector(3,k,calc(p,k));a=-ss[1];b=(a^2-ss[2])/2;c=(-ss[3]-a*ss[2]-b*ss[1])/3;
f=x^6+a*x^5+b*x^4+c*x^3+p*b*x^2+p^2*a*x+p^3;
if(ss!=[3,-15,63] || !polisirreducible(f),error("Prym Frobenius"));
R=polresultant(f,subst(f,x,y*x),x);fac=factor(R);
if(matsize(fac)[1]!=3,error("factorization"));
for(i=1,matsize(fac)[1],my(h=fac[i,1],n=poliscyclo(h));if(n && (n!=1 || fac[i,2]!=6),error("root of unity"));print([poldegree(h),fac[i,2],n]));
print("Prym at 7: ",ss," ",f);
