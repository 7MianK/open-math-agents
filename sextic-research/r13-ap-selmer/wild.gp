read("refine.gp");
{inertia(n,p)=
  my(a=if(p==2,4,3),modulus=p^a,c=if(p==2,8,9),P=idealprimedec(nf,p)[1],bank=List());
  if(P.e!=3||P.f!=1,error("unexpected decomposition"));
  for(i=0,modulus+modulus/p-1,
    my(d=if(i<modulus,i,1),z=if(i<modulus,1,(i-modulus)*p));
    my(h=(z-d)^6+z^6+(z+d)^6,e=valuation(h,p),k=valuation(n,p));
    if(e>1,error("sixth sum valuation"));
    if((e-k)%6 || lift(Mod(h/p^e/(n/p^k),c))!=1,next);
    my(el=2*d^2-rr*z^2);
    if(!#select(t->nfislocalpower(nf,P,t/el,2),Vec(bank)),listput(bank,el)));
  [P,Vec(bank)];
}
{wild(n,s)=
  my(G=groupclasses(n,2,rr),cuts=List());
  forprime(p=2,3,my(data=inertia(n,p),P=data[1],v=data[2]);
    my(nexts=select(k->#select(t->nfislocalpower(nf,P,n*t/G[k[1]+1],2),v),s));
    if(nexts!=s,listput(cuts,[p,#nexts]));s=nexts;if(!#s,break));
  [Vec(cuts),s];
}
