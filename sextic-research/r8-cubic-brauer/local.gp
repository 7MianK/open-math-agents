cubic_masks(p,e,cap)={
 my(out=Map(),j,g,w,r,rt,z,v,L,mask,weight,cr);
 if(p%3==1,j=(-1+sqrt(Mod(-3,p)))/2,j=ffgen(Mod(1,p)*(x^2+x+1),'J));
 if(j^2+j+1!=0,error("root of unity"));
 for(y=1,min(p-1,cap),
   if((1+y^2)%p==0,next);
   g=1+j*(y^2);w=1+j^2*(y^2);
   if(!g||!w,next);
   if(p%3==1,cr=(g/w)^((p-1)/3*e),cr=g^((p^2-1)/3*e));
   weight=if(cr==1,0,if(cr==j,1,if(cr==j^2,2,error("bad value"))));
   r=Mod(-1-y^6,p);if(!r||!issquare(r),next);
   if(p%3==1&&r^((p-1)/3)!=1,next);
   z=sqrtn(r,6,&rt);
   for(i=1,gcd(p-1,6),z=z*rt;v=lift(z);L=[y^2+v^2,1+v^2,1+y^2];
       if(prod(k=1,3,L[k])%p==0,next);
       mask=sum(k=1,3,(1-kronecker(L[k],p))/2*2^(k-1))+8*weight;
       if(!mapisdefined(out,mask),mapput(out,mask,[y,v])));
   if(#out==24,break)
 );
 if(#out==24,vector(24,i,mapget(out,i-1)),[])
};
