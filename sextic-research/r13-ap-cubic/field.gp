K=bnfinit(f,1); h=if(#K.cyc,K.cyc[1],1); if(h%3==0,print(["three",K.cyc]);quit); E=if(h%3==1,h,2*h); ff=Set(concat(factor(K.index)[,1]~,factor(C)[,1]~));PP=List();key=List();gs=List();
{for(i=1,#ff,p=ff[i];
dec=idealprimedec(K,p);
for(j=1,#dec,z=dec[j];
listput(PP,z);
listput(key,[p,z.e,z.f,if(z.f==1,eval(Str(nfmodpr(K,x,z))),-1)]);
listput(gs,bnfisprincipal(K,idealpow(K,z,E),4)[2])));
};
nP=#PP; u=bnfunits(K)[1]; for(j=1,#u-1,listput(gs,u[j]));gs=Vec(gs);key=Vec(key);PP=Vec(PP);
print(["meta",K.disc,K.index,K.cyc,key,#gs-nP]);
rat(q)={if(q%3==2,return(1));
for(j=2,1000,if(Mod(j,q)^((q-1)/3)!=1,return(j)));
error("no rational cubic character");
};
{for(k=1,nP,p=key[k][1];
if(p<5 || K.index%p==0 || valuation(C,p)%3==0 || key[k][3]!=1,next);
 rr=key[k][4];
ii=select(i->key[i][1]==p && i!=k && (p^key[i][3]-1)%3==0,[1..nP]);
vv=List();
for(j=1,#ii,i=ii[j];
 bid=idealstar(K,idealhnf(K,PP[i]),1,3);
 ex=vector(#gs,t,if(t==i,0,ideallog(K,gs[t],bid)[1]%3));
 listput(vv,[ideallog(K,rat(p),bid)[1]%3,ideallog(K,rr-x,bid)[1]%3,ex]));
print(["support",k,Vec(vv)]))};

{if(bnfcertify(K)!=1,error("uncertified class group"));
for(j=1,#PP,if(idealhnf(K,nffactorback(K,gs[j]))!=idealhnf(K,idealpow(K,PP[j],E)),error("bad ideal representative")));
}
