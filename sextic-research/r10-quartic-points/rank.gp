read("curves.gp");
Q=[124565937721,46810862929820044];print([ellmul(E,P,2),ellheight(E,P),ellheight(E,Q),ellheightmatrix(E,[P,Q])]);print(ellrank(E,2,[P,Q]));quit
