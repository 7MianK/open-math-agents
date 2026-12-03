f=x^3-x^2-2716798806*x-54668111641344;
k=bnfinit(f,1);print(["class",k.disc,k.cyc,k.reg]);print(["3primary",bnfcertify(k,1)]);
