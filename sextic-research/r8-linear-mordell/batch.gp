default(parisizemax, 384000000);
curves=readvec("models.txt");
for(i=1,#curves,b=curves[i];E=ellinit([0,b]);r=ellrank(E);t=elltors(E);print([b,r,t]))
