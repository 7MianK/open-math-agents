read("explicit.gp");
badsample(mask,p0)={p=p0;pr=idealprimedec(kk,p);my(exp0=if(p==19,-1,1));for(n=0,5000,for(eps=0,1,for(ch=0,1,my(t=if(eps,-n,n),frm=if(ch,apply(polrecip,G),G),ws=if(ch,a-th*t,a*t-th),L=select(i->bittest(mask,i-1),[1..4]),ok=Set(apply(i->code(sigs[i]*subst(frm[i],x,t)),L)));if(#ok==1&&sym(ws)!=exp0,print(["quotient",mask,p,if(ch,[1,t],[t,1]),sym(ws)]);return()))));error("missing witness")};
badsample(11,3);badsample(13,19);badsample(14,2);
