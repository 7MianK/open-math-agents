exportelt(B,M)={return(vector(matsize(M)[1],i,my(z=lift(nfbasistoalg(B,M[i,1])),t=denominator(z));[t*polcoef(z,0),t*polcoef(z,1),t,M[i,2]]));};
run(d)={my(B=bnfinit(x^2-d,1),P=idealprimedec(B,19)[1],cl=bnfisprincipal(B,P,0),J=idealhnf(B,1));if(!bnfcertify(B),error("uncertified"));for(j=1,#B.cyc,my(ex=lift(-cl[j]/Mod(3,B.cyc[j])));J=idealmul(B,J,idealpow(B,B.gen[j],ex,1),1));my(M=bnfisprincipal(B,idealmul(B,P,idealpow(B,J,3)),7));if(M[1]!=0*cl,error("not principal"));print([d,B.cyc,B.tu[1],exportelt(B,M[2]),if(d>0,exportelt(B,bnfunits(B)[1][1]),[])]);};
run(-1182386890653);
run(394128963551);
