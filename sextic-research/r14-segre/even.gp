E=ellinit([0,0,0,-12,-20]);
print("discriminant ",E.disc);
print("rank bounds and generators ",ellrank(E));
print("torsion ",elltors(E));
forprime(p=5,31,print("good p=",p," order=",ellcard(E,p)));
