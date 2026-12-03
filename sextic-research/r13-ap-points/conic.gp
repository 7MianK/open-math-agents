{classquartic(n,m,lab,h)=
 my(pol=z^3+30*z^2+60*z+12,theta=Mod(z,pol),T=ellrankinit(ellinit([0,30*n,0,30*m*n^2,6*m*n^3])),G=ell2cover(T),beta=Mod(1,pol));if(m==3,theta=6/theta);
 for(j=1,#G,if(bittest(lab,j-1),my(Q=G[j][1],A=substpol(simplify(G[j][2][1]*y^2),y^2,Q));beta*=polcoef(A-n*theta*Q,0)));
 my(B=matconcat(vector(3,j,vector(3,k,polcoef(lift(theta^(j-1)),k-1))~)));
 my(Q=vector(3,i,matrix(3,3,j,k,(B^-1*vector(3,l,polcoef(lift(beta*theta^(j+k-2)),l-1))~)[i])));
 my(W=Q[3]*denominator(Q[3]),base=qfsolve(W));if(type(base)!="t_COL",error("empty conic ",base));
 my(P=qfparam(W,base)*[x^2,x,1]~,u=subst(P,x,1));
 if(P~*Q[3]*P,error("conic parametrization mismatch"));
 my(raw=-P~*Q[2]*P/n,AD=content(raw),sf=core(numerator(AD)*denominator(AD)),q=raw/AD*sf);
 if(denominator(q)!=1,error("squarefree content conversion"));
 my(hd=1,mm,mr,mmx,red,pts,ans=List(),sc=1,rd=0);
 my(tr=sqrtint(numerator(AD/sf)),br=sqrtint(denominator(AD/sf)));if((tr/br)^2!=AD/sf,error("square content"));
 \\ For homogeneous quartic, map reduced projective x back by composing the two recorded binary transformations.
 my(qm=hyperellminimalmodel(q,&mm));red=hyperellred(qm,&mr);pts=hyperellratpoints(red,h);
 my(HH=mr[2],GG=mm[2],M=GG*HH);
 my(params=List());listput(params,[1,0]~);listput(params,M*[1,0]~);
 for(j=1,#pts,listput(params,M*[pts[j][1],1]~));
 for(j=1,#params,my(v=params[j],s=if(v[2],subst(P,x,v[1]/v[2]),vector(3,i,polcoef(P[i],2))~),w=0);
   if(s==[0,0,0]~,next);my(ar=-s~*Q[2]*s/n);if(!issquare(ar,&w)||!w,if(j>2,error("quartic inverse"));next);
   my(XX=s~*Q[1]*s/w^2,YY=0);
   if(!issquare(XX^3+30*n*XX^2+30*m*n^2*XX+6*m*n^3,&YY),error("Weierstrass image"));
   listput(ans,[numerator(XX),denominator(XX),numerator(YY),denominator(YY)]));
 [lab,Vec(ans),Vec(qm),Vec(red),#pts];}
