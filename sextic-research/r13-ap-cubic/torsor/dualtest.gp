f=x^3-x^2-2716798806*x-54668111641344;K=bnfinit(f,1);ps=[2,3,5,17,22713910537];C=3^2*5^2*17^2*22713910537;
if(#K.cyc,error("compute explicit other ideal representatives"));G=List();PP=List();meta=List();
{for(i=1,#ps,p=ps[i];dec=idealprimedec(K,p);for(j=1,#dec,pr=dec[j];gg=bnfisprincipal(K,pr,4)[2];listput(PP,pr);listput(G,gg);listput(meta,[p,pr.e,pr.f,if(pr.f==1,lift(nfmodpr(K,x,pr)),-1)])));};
listput(G,bnfunits(K)[1][1]);G=Vec(G);PP=Vec(PP);print(["meta",Vec(meta)]);
{for(i=1,4,p=ps[i];my(D=if(p==3,4,2),dep=p^D,ii=select(j->PP[j].p==p,[1..#PP]),set=List(),bids=List(),data=List());
for(j=1,#ii,my(k=ii[j],P=PP[k]);if(p==3,my(bd=idealstar(K,idealpow(K,P,2),1,3));listput(bids,bd);listput(data,[Vec(bd.cyc),Vec(ideallog(K,2,bd)),vector(#G,jj,Vec(ideallog(K,if(jj==k,matconcat([G[jj],Mat([p,-1])]~),G[jj]),bd)))])));
for(ch=1,2,for(t=0,if(ch==1,dep-1,dep/p-1),my(xi=if(ch==1,t,1),b=if(ch==1,1,p*t),al=xi-b*x,rec=List());for(j=1,#ii,my(v=idealval(K,al,PP[ii[j]]));if(v>=if(p==3,D-1,D),listput(rec,[-1,[]]),listput(rec,[v%3,if(p==3,Vec(ideallog(K,al/p^v,bids[j])),[])])));listput(set,Vec(rec))));print(["local",p,Vec(data),Set(Vec(set))]));};
