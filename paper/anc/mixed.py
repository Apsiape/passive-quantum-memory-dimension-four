"""Physical Z4 x Z2 shifts and Fourier characters on a 2 x 2 torus."""
from itertools import product
from json import dumps
A=list(product(range(4),repeat=4))
B=list(product(range(2),repeat=4))
W=[]
pool=[]
for x in A:
    for y in B:
        z=tuple((a+2*b)%4 for a,b in zip(x,y))
        if any(y[i]!=y[i^1] for i in range(4)): continue
        if all(z[i]==z[i^1]==z[i^2] for i in range(4)): pool.append((x,y))
        if not any(z): W.append((x,y))
def pair(x,y):
    return sum(a*b+2*c*d for a,b,c,d in zip(x[0],y[0],x[1],y[1]))%4
T=list(product(A,B))
B0=[z for z in T if all(not pair(v,z) for v in W)]
assert len(W)*len(B0)==len(T)
print(dumps(dict(physical=len(pool)*len(T),virtual=len(W)*len(T),orthogonal=len(B0)),sort_keys=True))

