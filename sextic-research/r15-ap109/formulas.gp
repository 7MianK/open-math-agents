read("curve.gp");
mappt(a,h)={my(s=a*h^6,ss=lift(s),n=nfeltnorm(K,h),b1=polcoef(ss,1),b2=polcoef(ss,2),x0=D*a^2*h^6/n^2,y0=12*D^2*a^2*(b1-b2*(30+th))*h^3/(Mod(deriv(f),f)*n^3),B0=-4*D^3*nfeltnorm(K,a)*a^3);if(nfelttrace(K,s)!=0||y0^2!=x0^3+B0||nfeltnorm(K,x0)!=D^3*nfeltnorm(K,a)^2||nfelttrace(K,x0/a)!=0,error("incorrect map"));return([Vec(lift(x0)),Vec(lift(y0))]);};
ae=(2-4*th)/Mod(deriv(f),f);
if(nfeltnorm(K,(2-4*th))!=4*(3^6+2^6+1),error("bad AP"));
print(["planted AP d=1,z=2",mappt(ae,1)]);
h=th+3;ae=(2-4*th)/(Mod(deriv(f),f)*h^6);print(["planted nonscalar h",mappt(ae,h)]);
p=740945129;D0=idealprimedec(K,p);if(#D0!=3||!vecmin(apply(Q->Q.e*Q.f==1,D0))||vecsort(apply(Q->idealval(K,c,Q),D0))!=[0,0,1],error("wrong inertia"));print(["sixth-power independence valuations",apply(Q->idealval(K,c,Q),D0)]);
