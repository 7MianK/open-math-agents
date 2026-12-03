phase(f,c)={
  my(n=f^2+c^2,k=c^2*(f^4+f^2*c^2+c^4),a=-4*n,b=-12*k*n-8*n^4,cc=-12*k^2*n+20*k*n^4-4*n^7,d=n*k^2*(n^3-4*k));
  my(v=[[0,4*n^2,0,16*n*k,16*k^2],[0,-n^2,0,n*k,0],[0,cc,0,b*d,a*d^2]]);
  for(i=1,3,my(E=ellinit(v[i]),r=ellrank(E,0),T=elltors(E));print([f,c,i,r[1],r[2],T[1],T[2],r[4]]);if(i==1 && r[2]==0 && T[1]==3,break);if(i==2 && r[2]==0 && T[1]==2,break);if(i==3 && r[2]==0 && T[1]==1,break));
};
