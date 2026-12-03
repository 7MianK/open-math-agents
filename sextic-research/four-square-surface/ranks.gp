torsionpoints(E) = {
  my(t=elltors(E), points=List([[0]]));
  for(i=1,#t[3],
    my(old=Vec(points));
    for(j=1,t[2][i]-1,
      for(k=1,#old,listput(points,elladd(E,old[k],ellmul(E,t[3][i],j))))));
  if(#points!=t[1],error("torsion count"));
  Vec(points)
};
witness(T,S,j,P) = {
  my(t=3*T,D=T^3-4*S,C=T^3-S,x,y,U,F,E,L,W,A);
  if(#P==1 || P[1]==0,return(0));
  [x,y]=P;
  if(j<=2,
    if(!issquare(x/t,&W),return(0));
    if(j==1,U=W;if(!issquare(U^2+T,&F),return(0)),
            F=W;if(!issquare(F^2-T,&U),return(0)));
    if(U==0 || F^6-U^6-S<=0 || !ispower(F^6-U^6-S,6,&E),return(0)),
    if(j==3 || j==4,
      if(j==3,
        if(!issquare(x/(4*t),&E),return(0));L=abs(y)/(4*t^2),
        if(!issquare(-t*D/x,&E),return(0));L=abs(y*E^3/(t^2*D)));
      if(!issquare((L-T)/2,&U),return(0)),
      if(j==5,
        if(!issquare(x/t,&E),return(0));A=abs(y/t^2),
        if(!issquare(-t*C/x,&E),return(0));A=abs(y*E^3/(t^2*C)));
      if(!issquare(T^2+4*A^2,&L) || !issquare((L-T)/2,&U),return(0)));
    if(!issquare(U^2+T,&F),return(0)));
  if(F==0 || E==0 || U==0,return(0));
  (F^6==U^6+S+E^6 && F^2==U^2+T)
};
certify(b,c,d,j) = {
  my(T=b^2+c^2+d^2,S=b^6+c^6+d^6,t=3*T,C=T^3-S,D=T^3-4*S,M,r,points);
  M=if(j==1 || j==2,ellinit([0,if(j==1,1,-1)*3*T^2,0,t*C,0]),
       ellinit([0,0,0,0,[0,0,-16*t^3*D,4*t^3*D^2,-t^3*C,t^3*C^2][j]]));
  if(M.disc==0,error("singular"));
  r=ellrank(ellminimalmodel(M));
  if(r[2]!=0,error("rank bound is nonzero"));
  points=torsionpoints(M);
  for(i=1,#points,if(witness(T,S,j,points[i]),error("torsion point gives witness")));
  print([b,c,d,j,r[1],r[2],#points])
};
checkplants() = {
  my(T=3,U=1/4,F=7/4,E=5/3,S=F^6-U^6-E^6,t=3*T,C=T^3-S,D=T^3-4*S,A=2*U^2+T);
  my(P=[[t*U^2,t*U*E^3],[t*F^2,t*F*E^3],[4*t*E^2,4*t^2*A],
        [-t*D/E^2,t^2*D*A/E^3],[t*E^2,t^2*U*F],[-t*C/E^2,t^2*C*U*F/E^3]]);
  for(j=1,6,if(!witness(T,S,j,P[j]),error("planted witness missed")));
};
