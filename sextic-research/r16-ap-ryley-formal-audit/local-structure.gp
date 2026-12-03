read("../r16-ap-ryley/hyper.gp");
bn=apply(g->bnfinit(g,1),pols);for(k=1,2,if(!bnfcertify(bn[k])||bn[k].no!=1,error("uncertified")));
SG=vector(2,k,my(ps=concat(idealprimedec(fs[k],2),idealprimedec(fs[k],3)),v=bnfunits(bn[k],ps));apply(a->nfbasistoalg(fs[k],nffactorback(fs[k],a)),v[1]));
gener=concat(apply(a->[a,1],SG[1]),apply(a->[1,a],SG[2]));n=#gener;
allg=vector(2^n,i,vector(2,k,prod(j=1,n,if(bittest(i-1,j-1),gener[j][k],1))));
live=select(i->issquare(prod(k=1,2,nfeltnorm(fs[k],allg[i][k]))),[1..#allg]);print(["gen,norm",n,#live]);
realcode(d)={my(si=concat(vector(2,k,nfeltsign(fs[k],d[k]))));return(sum(j=1,#si,(si[j]<0)*2^(j-1)))};
addr(c,V)={if(setsearch(V,c),return(V));return(Set(concat(V,apply(v->bitxor(v,c),V))))};
rv=[0];for(j=-500,50,s=j/10;if(subst(f,x,s)>0,rv=addr(realcode(vector(2,k,s-tt[k])),rv)));if(#rv!=4,error("real rank"));live=select(i->setsearch(rv,realcode(allg[i])),live);print(["reals",#live]);
localcode(k,a,pr,bid,pi)={my(v=idealval(fs[k],a,pr),r=ideallog(fs[k],a/pi^v,bid));return(v%2+sum(i=1,#r,(r[i]%2)*2^i))};
localdata(p)={my(ps=vector(2,k,idealprimedec(fs[k],p)[1]),bb=vector(2,k,idealstar(fs[k],idealpow(fs[k],ps[k],1+2*ps[k].e*(p==2)),1,2)),pi=vector(2,k,nfbasistoalg(fs[k],ps[k][2])));return([ps,bb,pi])};
cc(d,ld)={my(ps=ld[1],bb=ld[2],pi=ld[3]);return(localcode(1,d[1],ps[1],bb[1],pi[1])+256*localcode(2,d[2],ps[2],bb[2],pi[2]))};
for(k=1,2,p=[3,2][k];ld=localdata(p);V0=[0];for(j=1,3,V0=addr(cc(D[j],ld),V0));maxv=if(p==3,2,8);for(j=-3000,3000,if(#V0==maxv,break);a=subst(f,x,j);if(a!=0&&issquare(a+O(p^20)),my(old=#V0);V0=addr(cc(vector(2,k,j-tt[k]),ld),V0);if(#V0>old,print(["new local generator",p,j,valuation(a,p),#V0]))));if(#V0!=maxv,error(["missing local generators",p,#V0,V0]));live=select(i->setsearch(V0,cc(allg[i],ld)),live);print(["prime",p,"full local",#V0,"Selmer survivors",#live,apply(i->i-1,live)]));

for(k=1,2,print(["field",k,bn[k].disc,bn[k].no,SG[k],vector(2,i,apply(t->[t.e,t.f],idealprimedec(fs[k],[2,3][i])))]));
