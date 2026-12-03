\\ PARI/GP 2.17.2. The first two entries of ellrank bound the rational rank.
for(i=1,2,K=[236091,313625][i]; E=ellinit([0,0,0,0,-K^3]); R=ellrank(E); print(K," rank bounds ",[R[1],R[2]]," torsion order ",elltors(E)[1]))
K=4953; E=ellinit([0,0,0,0,-432*K^2]); R=ellrank(E); print(K," cubic rank bounds ",[R[1],R[2]]," independent points ",R[4])
quit
