K=bnfinit(f,1); h=if(#K.cyc,K.cyc[1],1); if(h%3==0,print(["three",K.cyc]);quit); E=if(h%3==1,h,2*h); ff=Set(concat([2],pvals));PP=List();key=List();gs=List();
{for(i=1,#ff,p=ff[i];
dec=idealprimedec(K,p);
for(j=1,#dec,z=dec[j];
listput(PP,z);
listput(key,[p,z.e,z.f,if(z.f==1,eval(Str(nfmodpr(K,x,z))),-1)]);
listput(gs,bnfisprincipal(K,idealpow(K,z,E),4)[2])));
};

nP=#PP; u=bnfunits(K)[1]; for(j=1,#u-1,listput(gs,u[j]));gs=Vec(gs);key=Vec(key);PP=Vec(PP);
print(["meta",K.disc,K.index,K.cyc,key,#gs-nP]);
{if(!polisirreducible(f)||K.disc!=-1188||K.index!=16||#K.cyc||bnfcertify(K)!=1||#gs!=#PP+1,error("invalid field"));

for(j=1,#pvals,if(!isprime(pvals[j]),error("composite support")));
for(j=1,#PP,if(idealhnf(K,nffactorback(K,gs[j]))!=idealhnf(K,PP[j]),error("bad ideal generator")));
if(vector(2,k,[PP[k].e,idealval(K,1-x,PP[k])])!=[[2,5],[1,1]],error("2-adic orders"));
if(PP[3].p!=3||PP[3].e!=3||idealval(K,x,PP[3])!=1||PP[4].p!=7||PP[4].f!=3||valuation(C,7)%6!=0||valuation(C,3)%6!=1,error("wild chart hypotheses"));
my(th=Mod(zalgebra,zalgebra^3+15*zalgebra^2+15*zalgebra+33),a=x,b=y,c=-x-y);
if(((b-c)^2-th*a^2)*((c-a)^2-th*b^2)*((a-b)^2-th*c^2)!=2*(1-th)^2*(a^6+b^6+c^6),error("product identity"));}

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

{my(S=List(),T=List(),bb=idealstar(K,idealhnf(K,27),1,3),pre=vector(#gs),v3,gn,ym,nm,al,cv,lc);

for(j=1,#gs,v3=if(j==3,E,0);gn=if(v3,matconcat([gs[j],Mat([x,-v3])]~),gs[j]);pre[j]=Vec(ideallog(K,gn,bb)%3));
for(m=0,80,for(n=0,80,if(m%3 || n%3,
nm=m^3+15*m^2*n+15*m*n^2+33*n^3;v3=valuation(nm,3);
if((v3-valuation(C,3))%3==0 && setsearch([1,8],lift(Mod(nm/3^v3,9)/Mod(C/3^valuation(C,3),9))),al=nfbasistoalg(K,nfeltdiv(K,m-n*x,x^v3));listput(S,Vec(ideallog(K,al,bb)%3)));
nm=m^6+15*m^4*n^2+15*m^2*n^4+33*n^6;v3=valuation(nm,3);
if((v3-valuation(C,3))%6==0 && lift(Mod(nm/3^v3,9)/Mod(C/3^valuation(C,3),9))==1,al=nfbasistoalg(K,nfeltdiv(K,m^2-n^2*x,x^v3));listput(T,Vec(ideallog(K,al,bb)%3)));)));
print(["three",pre,Set(Vec(S)),Set(Vec(T))]);}
{my(S=List(),T=List(),dec=idealprimedec(K,7),bb=idealstar(K,idealhnf(K,dec[1]),1,3),pre=vector(#gs),nm,v7,al,v,gn);

for(j=1,#gs,v7=if(j==4,E,0);gn=if(v7,matconcat([gs[j],Mat([7,-v7])]~),gs[j]);pre[j]=Vec(ideallog(K,gn,bb)%3));
for(m=0,6,for(n=0,6,if(m||n,
nm=m^3+15*m^2*n+15*m*n^2+33*n^3;v=lift(Mod(nm,7)/Mod(C/7^valuation(C,7),7));if(v==1||v==6,listput(S,Vec(ideallog(K,m-n*x,bb)%3)));
nm=m^6+15*m^4*n^2+15*m^2*n^4+33*n^6;v=lift(Mod(nm,7)/Mod(C/7^valuation(C,7),7));if(v==1,listput(T,Vec(ideallog(K,m^2-n^2*x,bb)%3)));)));
print(["seven",pre,Set(Vec(S)),Set(Vec(T))]);}
good(q)={my(six=Set(vector(q,k,lift(Mod(k-1,q)^6))),t=List(),kfield=List(),vv=List(),qq=idealprimedec(K,q),pole=setsearch(six,C%q)!=0);
for(m=0,(q-1)/2,if(setsearch(six,lift(subst(f,x,Mod(m,q)^2)/C)),listput(t,m);
listput(kfield,issquare(Mod(d*(aa^2*(aa^2+3*m^2)^2+32*bb^6),q)))));
t=Vec(t);
for(i=1,#qq,pp=qq[i];
if((q^pp.f-1)%3==0,bid=idealstar(K,idealhnf(K,pp),1,3);
al=nfmodpr(K,x,pp);
listput(vv,[ideallog(K,rat(q)^2,bid)[1]%3,vector(#gs,j,ideallog(K,gs[j],bid)[1]%3),vector(#t,j,if(t[j]^2==al,-1,ideallog(K,t[j]^2-x,bid)[1]%3))])));
print(["good",q,t,Vec(kfield),pole,issquare(Mod(d,q)),Vec(vv)])};

forstep(q=5,19,14,if(gcd(q,6*C*d*K.disc)==1,good(q)));
rel=(1-x)^2*C/64;
vrel=vector(#PP,j,idealval(K,rel,PP[j])%3);
{forprime(q=5,89,if(gcd(q,6*C*K.disc)>1,next);

 my(DD=idealprimedec(K,q),logv,gl,gen,forms,chars=List(),test=List(),poles=List(),basis=List(),ff=Set(vector(q,k,lift(Mod(k-1,q)^6))));
 for(i=1,#DD,if((q^DD[i].f-1)%3==0,my(bid=idealstar(K,idealhnf(K,DD[i]),1,3),gv=vector(#gs,j,ideallog(K,gs[j],bid)[1]%3),s=ideallog(K,rat(q)^2,bid)[1]%3,rr=ideallog(K,rel,bid)[1]%3,ee=ideallog(K,4,bid)[1]%3);
listput(basis,[s,rr,ee,gv]);
listput(chars,bid);
listput(poles,DD[i])));
if(!#basis,next);

 for(k=0,q,my(aa=if(k<q,k,1),bb=if(k<q,1,0),cc=-aa-bb,nn=aa^6+bb^6+cc^6);

 if(!setsearch(ff,lift(Mod(nn,q)/Mod(C/32,q))),next);
 forms=[(bb-cc)^2-x*aa^2,(cc-aa)^2-x*bb^2,(aa-bb)^2-x*cc^2];
 listput(test,vector(3,j,vector(#basis,i,if(nfmodpr(K,forms[j],poles[i])==0,-1,ideallog(K,forms[j],chars[i])[1]%3)))));
 print(["joint",q,vrel,Vec(basis),Vec(test)]));}
{for(k=1,#ff,my(q=ff[k],e=valuation(C,q)%3);
if(gcd(q,6*K.disc)>1 || !e,next);

 my(ii=select(j->key[j][1]==q,[1..#key]),bbb=List(),bs=List(),gg=0,ee=0,ws=List(),roots=polrootsmod(1+x^6+(x+1)^6,q));
 for(z=1,#ii,my(i=ii[z],bid);
if(key[i][3]!=1,error("expected split support"));

 if((q-1)%3==0,bid=idealstar(K,idealhnf(K,PP[i]),1,3);listput(bbb,bid);gg=ideallog(K,rat(q)^2,bid)[1]%3;ee=ideallog(K,4,bid)[1]%3;listput(bs,[i-1,gg,ee,vector(#gs,u,if(u==i,0,ideallog(K,gs[u],bid)[1]%3))]),listput(bs,[i-1,0,0,vector(#gs)])));
 for(v=1,#roots,my(a=lift(roots[v]),b=1,c=-a-b,al=[(b-c)^2-a^2*x,(c-a)^2-b^2*x,(a-b)^2-c^2*x]);
listput(ws,vector(3,j,vector(#ii,z,if(nfmodpr(K,al[j],PP[ii[z]])==0,-1,if((q-1)%3==0,ideallog(K,al[j],bbb[z])[1]%3,0))))));

 print(["ramified",q,e,Vec(bs),Vec(ws)]));}

if(#given,read("actual.gp"));{my(gbin=x^6+(x+1)^6+1);
if(poldisc(gbin)!=-2^6*3^7*11^3,error("wrong sextic discriminant"));
for(j=1,#pvals,my(p=pvals[j]);
if(p>400&&valuation(C/32,p)%6,my(roots=polrootsmod(gbin,p));
if(!#roots,error("required sextic root"));print(["large_root",p,lift(roots[1])])));}
