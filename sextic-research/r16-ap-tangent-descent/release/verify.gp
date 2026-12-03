lc0(u,i)={my(pa=pp[i],ord=idealval(K,u,pa),logs=ideallog(K,u/pi[i]^ord,B[i]),t=0,idx=0);for(j=1,#logs,if(B[i].cyc[j]%2==0,idx++;t+=2^idx*(logs[j]%2)));return(t+(ord%2))};
lc(u)={return(sum(i=1,nn,lc0(u,i)*2^offset[i]))};
span(gens)={my(v=[0]);for(i=1,#gens,v=Set(concat(v,apply(c->bitxor(c,gens[i]),v))));return(v)};
Fcode(m)={my(v=valuation(m,P),u=m/P^v);return(v%2+2*if(P==2,(u%8-1)/2,kronecker(u,P)==-1))};
{visit(k,t,n)=
 my(gs=ggs[k],r0=-1,ww=if(k==1,a*t-th,a-th*t),d0=if(k==1,a,-th),ss=0,mask=0,val,ord,lev,unst=0,rr,tmp,fixed=0,valuecode=-1,exact=1,lp,fnums=0,uid=0);
 total++;maxt=max(maxt,n);
 for(i=1,4,val=sg[i]*subst(gs[i],x,t);
   if(!val,exact=0;next);rr=Fcode(val);if(valuecode>=0 && valuecode!=rr,exact=0);valuecode=rr;lp=vecmin(vector(3,j,valuation(subst(derivn(gs[i],j),x,t)/j!,P)+j*n)); if(valuation(val,P)+(if(P==2,3,1))<=lp, fixed++;fnums+=(i<4);if(r0>=0 && rr!=r0,return());r0=rr));
 for(i=1,nn,ord=idealval(K,ww,pp[i]);lev=idealval(K,d0,pp[i])+n*pp[i].e;
   if(ord+1+2*(P==2)*pp[i].e<=lev,ss+=lc0(ww,i)*2^offset[i];mask+=(2^bits[i]-1)*2^offset[i],unst++;uid=i));
 if(unst==1 && pp[uid].e*pp[uid].f==1 && fnums==3 && exact,ss=lc(ww);for(i=1,#rat,mapput(found,bitxor(ss,rat[i]),1));return()); if(!unst && mapisdefined(found,ss),return()); if((!unst && (exact||fixed==4)) || n>=depth,
   for(j=0,2^nb-1,if(bitand(j,mask)==ss,for(i=1,#rat,mapput(found,bitxor(j,rat[i]),1))));return());
 for(j=0,P-1,visit(k,t+j*P^n,n+1));}
{runplace(q,tag)=
 P=q; pp=idealprimedec(K,P);nn=#pp; depth=if(P==2,18,if(P<10,11,5)); B=vector(nn,i,idealstar(K,idealpow(K,pp[i],1+2*(P==2)*pp[i].e),1,2)); pi=vector(nn,i,nfbasistoalg(K,pp[i][2]));bits=vector(nn,i,1+sum(j=1,#B[i].cyc,B[i].cyc[j]%2==0));offset=vector(nn,i,sum(j=1,i-1,bits[j]));nb=vecsum(bits);
rat=if(P==2,span(apply(lc,[2,-1,5])),span(apply(lc,[P,lift(znprimroot(P))])));
cols=apply(lc,ug);
print("cols ",[tag,P,nb,mdim,cols]);
found=Map(); total=0; maxt=0;
for(t=0,P-1,visit(1,t,1));visit(2,0,1);print("allowed ",[tag,P,maxt,total,Vec(found)]); if(tag,pl=if(tag==1,-th,a); code=lc(pl*nfeltnorm(K,pl));if(!mapisdefined(found,code),error(["lost planted point",tag,P,code]));print("planted ",[tag,P,code]));}

read("init.gp");
places=[2,3,7,13,17,19,23,37,41,43,193];
{for(tag=0,2,
 sg=if(!tag,[-1,1,-1,1], my(v=if(tag==1,apply(g->polcoef(g,0),G),apply(pollead,G)));vector(4,i,core(v[i]*v[4])));
 for(j=1,#places,runplace(places[j],tag)));}
