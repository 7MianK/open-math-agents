coeff=[0,48,0,279,0];
E=ellinit(coeff);P=[3,36];
n0=38776457838188931630310535915633825936656297634649354842167981469447216641;
step=41164047254956972722639265474696646304664903575647341627438528356506234880;
rows=[[2,8,4,1],[3,108,3,1],[7,10,2,2],[31,32,1,10],[67,40,1,51],[79,84,1,20],[139,156,1,34],[223,54,1,152]];
verify()={
  my(fp=ellformalpoint(E,12,'z),X=fp[1],Y=fp[2],Xp=((Y-36)/(X-3))^2-48-X-3,lf=(3-Xp)*(Xp^2+48*Xp+279));
  if(valuation(lf+31104*'z,'z)<2,error("formal linear coefficient failed"));
  print("864 L(P+V) = ",lf+O('z^4));
  foreach(rows,row,
  my(p=row[1],m=row[2],a=row[3],u=row[4],k=if(p==2,3,if(p==3,2,1)),target=if(p<5,12,6));
  my(Q=ellmul(E,P,m),z=-Q[1]/Q[2]);
  if(valuation(Q[1],p)!=-2*a || valuation(z,p)!=a || lift(Mod(z/p^a,p^k))!=u,error("small exact point failed"));
  print("exact formal parameter ", [p,m,a,u]);
  my(o=O(p^2048),Ep=ellinit(coeff+vector(5,i,o)),Pp=P+[o,o]);
  foreach([n0,n0+step,n0+2*step,n0-step],n,
    my(Qp=ellmul(Ep,Pp,m),X=ellmul(Ep,Pp,n)[1],X2=elladd(Ep,Pp,ellmul(Ep,Qp,(n-1)/m))[1],L=(3-X)*(X^2+48*X+279)/864,v=valuation(L,p));
    if(valuation(X-X2,p)<target+k+5 || v!=target || padicprec(L,p)<v+k || lift(L/p^v+O(p^k))!=1,error("p-adic multiple failed",[p,n]));
  );
  print("four full-index checks ", [p,target,1]);
);}
iferr(verify(),err,print("FAILED ",err);quit(1));
quit
