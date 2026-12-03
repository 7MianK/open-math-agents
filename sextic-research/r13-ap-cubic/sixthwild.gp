wild6(p)={my(pr=idealprimedec(K,p)[1],bd=idealstar(K,idealhnf(K,p^4),1,6),pi=nfbasistoalg(K,pr.gen[2]),v=valuation(C,p)-3*valuation(dd,p),tv=valuation(N,p),gsu=List(),loc=List(),pmod=if(p==2,8,9),depth=if(p==2,64,243),realgs=vector(#gs,j,Vec(ideallog(K,gs[j]/pi^idealval(K,gs[j],pr),bd))),gauge=Vec(ideallog(K,if(p==2,1,4),bd)),sm);
if(v<0 || v>2,error("wild valuation exceeded"));

for(ch=1,2,for(t=0,if(ch==1,depth-1,depth/p-1),my(d=if(ch==1,t,1),w=if(ch==1,1,p*t),hm=2*d^6+30*d^4*w^2+30*d^2*w^4+3*w^6,nn=valuation(hm,p));

if(nn==tv && lift(Mod(hm/p^nn,pmod)/Mod(N/p^tv,pmod))==1 && (p!=2||if(w%2,1,2)==dd),sm=Vec(ideallog(K,(2*d^2-x*w^2)/(dd*pi^v),bd));
for(h=0,if(p==2,0,2),listput(loc,vector(#sm,j,(sm[j]+h*gauge[j])%bd.cyc[j]))))));
print(["wild",p,Vec(bd.cyc),realgs,Set(Vec(loc))]);
};
wild6(2);wild6(3);
