read("curve.gp");
co=polcompositum(f,x^2-D,1)[1];S=nfinit(co[1]);rr=co[2];dd=co[3];z=varhigher("z",x);df=deriv(f);r=[rr,(-30-rr+12*dd/subst(df,x,rr))/2,(-30-rr-12*dd/subst(df,x,rr))/2];
if(!vecmin(apply(u->subst(f,x,u)==0,r))||#Set(r)!=3,error("roots failed"));
test(a,h)={my(v=apply(u->subst(lift(h),x,u),r),cc=apply(u->subst(lift(a),x,u),r),bb=vector(3,m,cc[m]*v[m]^6),n=prod(m=1,3,v[m]),x114=D*cc[1]^2*v[1]^6/n^2,h0=v[2]*v[3]/v[1]^2,U=(bb[2]-bb[3])/v[1]^6,y114=D*dd*cc[1]^2*U/h0^3,x123=-cc[1]*cc[2]*v[2]^2/v[3]^2,y123=cc[1]^2*cc[2]*v[1]^3/v[3]^3,rat=vector(3,m,v[m]^3/n),inv=vector(3));if(vecsum(bb)!=0||y123^2!=x123^3-cc[1]^3*cc[2]^2*cc[3]||y114^2!=x114^3-4*D^3*prod(m=1,3,cc[m])*cc[1]^3,error("quotient"));for(m=1,3,my(ww=nfroots(S,z^3-rat[m]/rat[1]));if(#ww!=1,error("inverse ambiguity"));inv[m]=ww[1]);if(inv!=v/v[1],error("wrong reconstructed projective ratios"));print(["all quotient/inverse tests passed",Vec(lift(h))]);};
aa=(2-4*th)/Mod(df,f);test(aa,1);h=th+3;test(aa/h^6,h);
