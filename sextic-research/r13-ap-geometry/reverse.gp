D=y^2+3391;
K=nfinit(D);
delta=Mod(y,D);
lam=559+3*delta;
P(u,v)=2*u^3+30*u^2*v+30*u*v^2+3*v^3;
Q(u,v)=2*(40*u^2+47*u*v+35*v^2);
T(u,v)=-706*u^3-990*u^2*v+690*u*v^2+559*v^3;
source(d,z)=P(d^2,z^2);
mordell(n)=ellinit([0,-3391*n^2]);
{recover(n,pt)=
  if(#pt<2,return(["infinity"]));
  my(Y=pt[2],X=pt[1],c=(Y+n*delta)/lam,rr=nfroots(K,x^3-c));
  if(!#rr,return(["outside the cubic image"]));
  if(#rr!=1,error("unexpected rational cubic root count"));
  my(h=lift(rr[1]),u=70*polcoef(h,1),v=polcoef(h,0)-47*polcoef(h,1));
  if(P(u,v)!=n || Q(u,v)!=X || T(u,v)!=Y,error("inverse"));
  my(d,z);
  if(!issquare(u,&d)||!issquare(v,&z)||d<=0||z<=d,return(["cubic only",u,v]));
  if(source(d,z)!=n,error("bad lift"));
  return(["AP",d,z]);}
{test(d,z,w)=
  my(n=source(d,z)/w^6, u=(d/w)^2,v=(z/w)^2, e=mordell(n),p=[Q(u,v),T(u,v)]);
  if(!ellisoncurve(e,p) || recover(n,p)!=["AP",d/w,z/w],error("planted point"));
  if(recover(n,ellneg(e,p))!=["outside the cubic image"],error("cube class"));
  print("twist ",n,", control (d,z,w)=",[d,z,w],", recovered ",recover(n,p));
  for(j=1,10,my(l=ellmul(e,p,j),r=recover(n,l));print(j," ",r[1]))}
test(1,2,1);
test(73,117,5);
