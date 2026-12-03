H=27*x^4-18*x^2-1;J=H+24*x;
print(["n3",polresultant(3*x^2+1,6*x*(9*x^3-9*x^2-9*x+1))]);
print(["n4",vector(4,i,polresultant(H,[x,x+1,3*x+1,J][i])),vector(4,i,polresultant(J,[x,x+1,3*x+1,H][i]))]);
models=[[0,-4,0,3,0],[0,-54,0,-324,1944],[0,18,0,-27,0],ellfromeqn(y^2-2*J)];
for(i=1,#models,E=ellinit(models[i]);print([E[1..5],ellglobalred(E)[1],ellrank(E),elltors(E)]))
