"""Independent combinatorics, Koszul pivots, semigroup series and eigenbasis transitions."""
import json
from math import comb,log,sqrt,sin,cos,atan2
from fractions import Fraction as F

def mult(p,a):
    m=p**a
    for j in [2,1,0]:
        n=p**(j+a-1)
        # 1+x+x^-1+y, choose the y's, number of x or x^-1, then positive count
        c={}
        for y in range(n+1):
            for h in range(n-y+1):
                prod=comb(n,y)*comb(n-y,h)%m
                if not prod: continue
                for z in range(h+1):
                    pair=(2*z-h,y)
                    c[pair]=(c.get(pair,0)+prod*comb(h,z))%m
        u=c.pop((0,0))
        inv=next(t for t in range(m) if (t*u)%m==1)
        r=p**j
        digits=sorted([i//r,k//r,(-v*inv)%m] for (i,k),v in c.items() if v)
        assert all(i%r==k%r==0 for (i,k),v in c.items() if v)
        if j<2: assert result==[u,digits]
        result=[u,digits]
    return result

def missing(d,k):
    # Distinct least nonzero digits and bounded offsets give the trial block size.
    s=d*d*k
    num=comb(7,2)
    def failure(b):
        return str(sum((-1)**i*comb(num,i)*F(1,b**(s*i)) for i in range(num+1)))
    return [s,s*num,[failure(4),failure(2)]]

def hom(d,l):
    # Each one-variable differential in t=1+x has image of dimension l-1,
    # hence is the sum of l-1 contractible arrows and two zero summands.
    # Tensor with one such complex at a time, tracking chain, null and boundary sizes.
    chain=[l**(d-4)]
    betti=chain[:]
    for j in range(4):
        def plus(v): return [a+b for a,b in zip(v+[0],[0]+v)]
        chain=[l*x for x in plus(chain)]
        betti=plus(betti)
    ranks=[0]
    for r,b in zip(chain,betti): ranks.append(r-b-ranks[-1])
    assert ranks[-1]==0
    return [chain[2],ranks[2],ranks[3],betti[2]]

def transition(t):
    # Taylor evolution in matrix-unit coordinates followed by a real rotation
    # of the entangled block. Evaluate the production bound only in the resulting eigenbasis.
    def step(v):
        a,b,c,d,h=v
        return [c-.5*a,d-.5*b,.5*a-c,.5*b-d,-1.75*h]
    v=[.45,.05,.05,.45,.4]
    s=v[:]
    for k in range(1,35):
        v=[t*b/k for b in step(v)]
        s=[x+y for x,y in zip(s,v)]
    a,b,c,d,h=s
    w=atan2(2*h,a-d)/2
    r,u=cos(w),sin(w)
    vectors=[[r,0,0,u],[0,1,0,0],[0,0,1,0],[-u,0,0,r]]
    p=[a*r*r+d*u*u+2*h*r*u,b,c,a*u*u+d*r*r-2*h*r*u]
    ent=sum(v*log(v) for v in p)+log(3)+(c+d)*log(2)
    bell=sum(x*(v[0]+v[3])**2/2 for x,v in zip(p,vectors))
    err=2*(r*u*(sqrt(p[0])-sqrt(p[3])))**2
    prod=energy=0
    for y,vy in zip(p,vectors):
        for x,vx in zip(p,vectors):
            for amp,rate,factor in [(vx[0]*vy[2]+vx[1]*vy[3],1,.5),
                                    (vx[2]*vy[0]+vx[3]*vy[1],.5,2),
                                    (sum((-1 if k>1 else 1)*vx[k]*vy[k] for k in range(4))/sqrt(2),1,1)]:
                flow=amp**2*rate
                prod+=flow*y*log(y/(factor*x))
                energy+=2*flow*(sqrt(y)-sqrt(factor*x))**2
    return [round(z,9) for z in (bell,ent,prod,energy,err)]

results={'signed':[mult(2,2),mult(2,3),mult(3,2),mult(5,2)],
         'tails':[missing(3,1),missing(1,1),missing(3,1),missing(1,4)],
         'entropy':[transition(0),transition(1/5)],
         'stack':[hom(d,l) for d in (4,5) for l in (2,3)]}
assert results['entropy'][0][1]-results['entropy'][1][1]>.2*(results['entropy'][1][0]-.5)**2
print(json.dumps(results,indent=2,sort_keys=True))

