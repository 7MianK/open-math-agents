for(i=1,2,E=ellinit(if(i==1,[0,3,0,9,0],[0,-1,0,1,0]));r=ellrank(E);t=elltors(E);if(r[2]!=0,error("rank"));pts=vector(t[1],j,ellmul(E,t[3][1],j));print([E[1..5],r[1..2],t[1],pts])); 
