from contact import *
def multiply(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def mono(f,k):
    a=[1]
    for _ in range(k):a=multiply(a,f)
    return a
def rint(a):
    v=a[:]+[0]*max(0,10-len(a))
    f=[1,0,5,0,10,0,10,0,5,0,1]
    for i in range(len(v)-1,9,-1):
        c=v[i]
        for j,x in enumerate(f):v[i-10+j]-=c*x
    return v[:10]
def rank(rows):
    rows=[list(r) for r in rows];i=0
    for k in range(len(rows[0])):
        j=next((j for j in range(i,len(rows)) if rows[j][k]%7),None)
        if j is None:continue
        rows[i],rows[j]=rows[j],rows[i];row=[x*pow(rows[i][k],-1,7)%7 for x in rows[i]]
        for j in range(i+1,len(rows)):
            t=rows[j][k];rows[j]=[(a-t*b)%7 for a,b in zip(rows[j],row)]
        i+=1
    return i
for t in sorted(solutions):
    if all(reps[i] in [(1,0,1),(0,0,0)] for i in t):continue
    fs=[reps[i] for i in t];z=list(map(sum,zip(*[rint(mono(f,6)) for f in fs])))
    assert all(x%7==0 for x in z)
    cols=[rint([0]*j+[6*k for k in mono(f,5)]) for f in fs for j in range(3)]
    print(fs,'ranks mod 7',rank(list(zip(*cols))),rank(list(zip(*cols,[-x//7 for x in z]))))
