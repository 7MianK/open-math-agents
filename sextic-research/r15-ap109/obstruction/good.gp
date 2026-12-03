read("setup.gp");
read("localdata.gp");
if(planted,forprime(p=5,300,if(!setsearch(Srat,p),print(["good",localdata(p)]))),print(["good",localdata(23)]);print(["good",localdata(103)]));
