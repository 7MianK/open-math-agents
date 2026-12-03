E=ellinit([0,-27]);
D=ellinit([0,-18,0,-27,0]);
r=ellrank(E); t=elltors(E);
rd=ellrank(D); td=elltors(D);
if(r[2] != 0 || rd[2] != 0 || t[1] != 2 || t[3] != [[3,0]], error("curve certificate failed"));
print("E rank bounds and rational torsion: ", r, "  ", t);
print("Dual rank bounds and rational torsion: ", rd, "  ", td);
quit
