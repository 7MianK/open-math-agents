from sixth import *
for d,z in [(1,2),(1,3),(2,3),(2,5),(3,7),(1,8346),(15473,42459)]:
    H=(z-d)**6+z**6+(z+d)**6;n=prod(p**(e%6) for p,e in factorint(H).items())
    print(json.dumps(six({'N':n,'FAB':[d,z,-1]},ctrl=[d,z])),flush=True)
