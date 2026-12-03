E=ellinit([0,-1,0,1,0]);
print("rank bounds, Sha bound, independent points = ",ellrank(E));
print("rational torsion = ",elltors(E));
print("finite reduction sizes = ",[ellcard(E,5),ellcard(E,7)]);
print("double (1,1) = ",ellmul(E,[1,1],2));
