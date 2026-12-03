A=x^2+18*x+27;
B=x^3+27*x^2+162*x+243;
f=A*B;
P=[x,81]; T=[A,0]; Q=[x+18,81];
if(subst(f,x,0)!=81^2||subst(f,x,-18)!=81^2||!polisirreducible(A)||!polisirreducible(B),error("model"));
Jadd(P,Q)={
  my(u=P[1],v=P[2],s=Q[1],t=Q[2]);
  my(a=gcdext(u,s),b=gcdext(a[3],v+t),g=b[3]);
  my(aa=a[1]*b[1],bb=a[2]*b[1],cc=b[2]);
  my(U=u*s/g^2,V=lift(Mod((aa*u*t+bb*s*v+cc*(v*t+f))/g,U)));
  while(poldegree(U)>2,U=(f-V^2)/U;U/=pollead(U);V=lift(Mod(-V,U)));
  U/=pollead(U);if(lift(Mod(f-V^2,U)),error("invalid reduced divisor"));return([U,V])
};
Jmul(P,n)={
  my(Q=[1,0]);while(n,if(n%2,Q=Jadd(Q,P));P=Jadd(P,P);n=n\2);return(Q)
};
