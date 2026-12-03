f=x^3+30*x^2+60*x+12; K=bnfinit(f,1); C=4*N; dd=if(N%2,1,2);
if(K.cyc!=[2] || K.disc!=366228 || bnfcertify(K)!=1,error("uncertified field"));
PP=List();bl=List();ff=Vec(factor(C)[,1]);S=List();va=List();allgen=List();
{for(i=1,#ff,p=ff[i];
dec=idealprimedec(K,p);
v=(valuation(C,p)-3*valuation(dd,p))%6;
opts=List();

for(j=1,#dec,listput(PP,dec[j]);
if(v&&dec[j].f==1,listput(opts,#PP)));

if(!v,listput(opts,0));
listput(bl,Vec(opts)));
};
{forprime(q=5003,6000,if(C%q,my(v=idealprimedec(K,q));
for(j=1,#v,if(bnfisprincipal(K,v[j],0)[1],classprime=v[j];
break(2)))));
}
virt=nfbasistoalg(K,nffactorback(K,bnfisprincipal(K,idealpow(K,classprime,2),4)[2]))^3;
us=[K.fu[1],K.fu[2],virt,Mod(-1,f)];PP=Vec(PP);bl=Vec(bl);
{forvec(ii=vector(#bl,j,[1,#bl[j]]),my(ids=vector(#bl,j,bl[j][ii[j]]),ideal=idealhnf(K,1), vv=vector(#PP),tmp);

for(j=1,#ids,if(ids[j],vv[ids[j]]=(valuation(C,ff[j])-3*valuation(dd,ff[j]))%6;
ideal=idealmul(K,ideal,idealpow(K,PP[ids[j]],vv[ids[j]]))));

tmp=bnfisprincipal(K,ideal,3);
if(tmp[1][1],next);

listput(allgen,nfbasistoalg(K,tmp[2]));
listput(va,vv));
};
gs=concat(Vec(allgen),us);nA=#allgen;
print(["six",nA,Vec(va),vector(#gs,j,Vec(nfeltsign(K,gs[j])))]);
rat6(q)={for(j=2,1000,if(kronecker(j,q)==-1 && (q%3!=1||Mod(j,q)^((q-1)/3)!=1),return(j)));
error("no generator");
};
sixlocal(q,isbad)={my(DD=idealprimedec(K,q),cc=List(),localroots=List(),hl,chars=List(),logg=List(),g0,ds=List(),ppid=List(),terms=List(),sixset,rr,gg,pr,bd,kk,base);
if(isbad,rr=Vec(lift(polrootsmod(2*x^6+30*x^4+30*x^2+3,q)));
for(i=1,#rr,listput(terms,[2*rr[i]^2,1])),sixset=Set(vector(q,k,lift(Mod(k-1,q)^6)));
for(r=0,(q-1)/2,if(setsearch(sixset,lift(Mod(2*r^6+30*r^4+30*r^2+3,q)/N)),listput(terms,[2*r^2,1])));
if(setsearch(sixset,lift(Mod(2,q)/N)),listput(terms,[2,0])));
for(i=1,#DD,pr=DD[i];
bd=idealstar(K,idealhnf(K,pr),1,6);
kk=gcd(q^pr.f-1,6);
g0=ideallog(K,rat6(q),bd)[1]%kk;
my(nt=if(isbad,select(j->PP[j].p==q&&idealhnf(K,PP[j])==idealhnf(K,pr),[1..#PP])[1],0));
listput(cc,[kk,g0,nt,vector(#gs,j,if(nt&&j<=nA&&va[j][nt],-1,ideallog(K,gs[j],bd)[1]%kk))]);
listput(chars,bd));
for(i=1,#terms,my(Z=(terms[i][1]-terms[i][2]*x)/dd);
listput(localroots,vector(#DD,j,if(nfmodpr(K,Z,DD[j])==0,-1,ideallog(K,Z,chars[j])[1]%cc[j][1]))));
print(["loc",q,isbad,Vec(cc),Vec(localroots)]);
};
{forprime(q=5,101,if(gcd(q,6*C*K.disc*classprime.p)==1,sixlocal(q,0)));
for(j=1,#ff,if(ff[j]>3 && gcd(ff[j],K.disc*classprime.p)==1,sixlocal(ff[j],1)));
}
