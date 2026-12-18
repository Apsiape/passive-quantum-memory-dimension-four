"""Separated residuals, signed prime-power powers, stacked face codes, density matrices."""
from itertools import product, combinations
from math import exp,sqrt,log
from fractions import Fraction
import json

def powers(p,a):
    m=p**a
    f=[(0,0),(1,0),(-1,0),(0,1)]
    pol={(0,0):1}
    for i in range(1,p**(a+1)+1):
        res={}
        for (x,y),v in pol.items():
            for u,w in f: res[x+u,y+w]=(res.get((x+u,y+w),0)+v)%m
        pol={t:v for t,v in res.items() if v}
        for j in range(3):
            if i!=p**(j+a-1): continue
            r=p**j
            if j==0: digits=pol
            assert pol=={(r*x,r*y):v for (x,y),v in digits.items()}
    inv=pow(digits[0,0],-1,m)
    return [digits[0,0],sorted([x,y,-v*inv%m] for (x,y),v in digits.items() if x or y)]

def trial(digits,pattern):
    # One virtual generator, 7 places, disjoint term sets checked by direct enumeration.
    seen=set()
    for i,j in combinations(range(1,8),2):
        for v,w in product(digits,repeat=2):
            a=tuple(8**i*t+8**j*u for t,u in zip(v,w))
            for t,h in pattern:
                key=(t,tuple(x+y for x,y in zip(a,h)))
                assert key not in seen
                seen.add(key)
    req=len(seen)//21
    masses=[]
    for b in [4,2]:
        p=Fraction(1,b**req)
        rem=1
        for j in range(2,8):
            for i in range(1,j):
                old=rem
                rem-=p*old
        masses.append(str(rem))
    return [req,len(seen),masses]

def stack(d,l):
    def cells(k):
        return {(v,I):j for j,(v,I) in enumerate(product(product(range(l),repeat=d),combinations(range(4),k)))}
    def boundary(k):
        domain=cells(k)
        cod=cells(k-1)
        cols=[]
        for v,I in domain:
            c=0
            for j in I:
                J=tuple(t for t in I if t!=j)
                r=list(v)
                r[j]=(r[j]+1)%l
                c^=(1<<cod[v,J])^(1<<cod[tuple(r),J])
            cols.append(c)
        return cols
    def rank(cols):
        b={}
        for c in cols:
            while c:
                k=c.bit_length()
                if k not in b:
                    b[k]=c
                    break
                c^=b[k]
        return len(b)
    s,t=boundary(2),boundary(3)
    for w in t:
        y=0
        while w:
            i=w.bit_length()-1
            w^=1<<i
            y^=s[i]
        assert not y
    a,b=rank(s),rank(t)
    return [len(s),a,b,len(s)-a-b]

def entropy(t):
    # order |00>,|01>,|10>,|11>, system first. Exact damping, no Hamiltonian rotation.
    I=range(4)
    def mat(f): return [[f(i,j) for j in I] for i in I]
    def mul(A,B): return mat(lambda i,j:sum(A[i][k]*B[k][j] for k in I))
    def dot(A,B): return sum(A[i][j]*B[i][j] for i in I for j in I)
    def func(A,f):
        x,m,y=A[0][0],A[0][3],A[3][3]
        b=(x+y)/2
        w=sqrt(((x-y)/2)**2+m*m)
        c=(f(b+w)-f(b-w))/(2*w)
        return mat(lambda i,j: ((c*(A[i][i]-b)+.5*(f(b+w)+f(b-w))) if i in [0,3] else f(A[i][i])) if i==j else c*A[i][j])
    z=exp(-1.5*t)
    p=[1/3+z*(.45-1/3),1/3+z*(.05-1/3)]
    p+=[.5-p[0],.5-p[1]]
    A=mat(lambda i,j:p[i] if i==j else .4*exp(-1.75*t) if {i,j}=={0,3} else 0)
    tau=[1/3,1/3,1/6,1/6]
    X=func(A,sqrt)
    L=func(A,log)
    for i in I: L[i][i]-=log(tau[i])
    F=(A[0][0]+A[3][3]+2*A[0][3])/2
    rhs=P=0
    for rate,delta in [(1,2),(.5,-2),(1,0)]:
        J=mat(lambda i,j:(1 if delta else (-1)**(i//2)/sqrt(2)) if j-i==delta else 0)
        Jd=list(zip(*J))
        Q=mul(Jd,J)
        B=mul(mul(J,A),Jd)
        C,E=mul(A,Q),mul(Q,A)
        P-=rate*dot(mat(lambda i,j:B[i][j]-.5*(C[i][j]+E[i][j])),L)
        R=mul(J,X)
        T=mul(X,mat(lambda i,j:J[i][j]*sqrt(tau[j]/tau[i])))
        rhs+=2*rate*sum((R[i][j]-T[i][j])**2 for i in I for j in I)
    e=2*X[0][3]**2
    assert P>=rhs>=4*e>=(F-.5)**2
    return [round(u,9) for u in (F,dot(A,L),P,rhs,e)]

o=(0,0,0)
x,y,z=(1,0,0),(0,1,0),(0,0,1)
data=dict(signed=[powers(p,a) for p,a in [(2,2),(2,3),(3,2),(5,2)]],
          stack=[stack(d,l) for d,l in product([4,5],[2,3])],
          tails=[trial(t,[(0,o)]) for t in [[x,y,z], [x], [(2,0,0),(1,1,0),(1,-1,0)]]]+
                [trial([x],[(1,o),(1,(0,-1,0)),(2,o),(2,(0,0,-1))])],
          entropy=[entropy(0),entropy(.2)])
print(json.dumps(data,indent=2,sort_keys=True))

