pair(p)={
  if(!isprime(p)||p<=3,error("bad prime"));
  for(x=0,p-1,
    my(r=Mod(-1-x^6,p),h,unity);
    if(!r,if(x,print([p,x,0]);return(),next));
    if(r^((p-1)/gcd(6,p-1))!=1,next);
    h=sqrtn(r,6,&unity);
    for(j=1,gcd(6,p-1),if(Mod(x,p)^5!=h^5,print([p,x,lift(h)]);return());h*=unity);
  );
  print([p,-1,-1])
};
