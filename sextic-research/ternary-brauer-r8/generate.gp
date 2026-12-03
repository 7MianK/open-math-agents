masks(p) = {
 my(m=Map(),r,z,rt,q,b,L);
 for(y=1,min(p-1,300),
   r=Mod(-1-y^6,p); if(!r || !issquare(r),next);
   if(p%3==1 && r^((p-1)/3)!=1,next);
   z=sqrtn(r,6,&rt);
   for(i=1,gcd(p-1,6),
     z=z*rt; q=lift(z);L=[y^2+q^2,1+q^2,1+y^2];
     if(prod(j=1,3,L[j])%p==0,next);
     b=sum(j=1,3,(1-kronecker(L[j],p))/2*2^(j-1));
     if(!mapisdefined(m,b),mapput(m,b,[y,q]));
   );
   if(#m==8,break);
 );
 return(if(#m==8,vector(8,i,mapget(m,i-1)),[]));
}
check(n) = {
 my(f=factor(n),p,w);
 for(i=1,matsize(f)[1],p=f[i,1]; if(p<=3 || f[i,2]%2==0,next);
    if(!isprime(p),error("composite"));w=masks(p);
    if(#w,print([n,p,w]);return()));
 print([n,0,[]]);
};
