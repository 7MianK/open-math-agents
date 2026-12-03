\\ Direct finite group proof for the saturation of the known elliptic point.
point(S,D,f,p)= [Mod(4*S*D,p)/f^4,Mod(4*S*D*(S+D),p)/f^6];
{
image(S,D,p)=
  my(Eimages=List(),n=S*D,u,v,x,y);
  for(a=0,p-1,for(b=0,p-1,
    if((S*a^6+D*b^6-1)%p==0,
      u=Mod(a,p)^2;v=Mod(b,p)^2;
      x=-4*n*u*v;y=4*n*(S*u^3-D*v^3);
      listput(Eimages,[x,y]))));
  for(a=1,p-1,if((S*a^6+D)%p==0,listput(Eimages,[0]);break));
  return(Set(Vec(Eimages)));
};
{
run_checks(S,D,f)=
  my(n=S*D,B=756,pr=[5,7,19,31,41],masks=matrix(3,B,i,j,1),E,P,T,ims,R);
  if(S-D!=f^6,error("wrong starting point"));
  for(i=1,#pr,
    my(p=pr[i]);
    E=ellinit([0,16*n^2],p);
    if(B%ellcard(E)!=0,error("invalid universal modulus"));
    P=point(S,D,f,p);T=[Mod(0,p),Mod(4*n,p)];
    if(!ellisoncurve(E,P)||!ellisoncurve(E,T),error("invalid point"));
    ims=image(S,D,p);
    for(j=0,2,R=ellmul(E,T,j);
      for(k=0,B-1,
        if(!setsearch(ims,R),masks[j+1,k+1]=0);
        R=elladd(E,R,P)));
    print("p=",p," group=",ellcard(E)," image=",#ims," remaining=",vector(3,j,vecsum(masks[j,]))));
  if(vecmax(abs(masks))!=0,error("coset survived"));
};
{
not_divisible(S,D,f,ell,j,p)=
  my(n=S*D,E=ellinit([0,16*n^2],p),P=point(S,D,f,p),T=[Mod(0,p),Mod(4*n,p)]);
  my(R=elladd(E,P,ellmul(E,T,j)));
  if(R==[0],error("torsion translate is zero"));
  for(x=0,p-1,my(ys=ellordinate(E,x));
    for(y=1,#ys,if(ellmul(E,[Mod(x,p),ys[y]],ell)==R,error("divisible"))));
  print("saturation ",[ell,j,p]);
};
S=2451910157011021615957946;D=2438846590886845507798417;f=4853;
run_checks(S,D,f);
wits=[[2,0,5],[3,0,5],[3,1,5],[3,2,7],[7,0,31]];
for(i=1,#wits,not_divisible(S,D,f,wits[i][1],wits[i][2],wits[i][3]));
\\ Check the sextic projection on a known rational linked solution, independent of the seed.
{
  my(s=365,d=364,n=s*d,E=ellinit([0,16*n^2]),u=1/9,v=1/9);
  my(P=[-4*n*u*v,4*n*(s*u^3-d*v^3)]);
  if(s*u^3+d*v^3!=1 || !ellisoncurve(E,P),error("invalid planted point"));
  forprime(p=5,50,if((6*n)%p,if(!setsearch(image(s,d,p),Mod(1,p)*P),error("lost planted point"))));
  print("positive control 365+364=3^6 OK");
};
