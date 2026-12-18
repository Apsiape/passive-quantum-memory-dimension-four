"""Laurent syndromes, fixed characters from transposed constraints, Jacobi."""
from itertools import product
from collections import Counter
from fractions import Fraction
from math import sqrt
import json

def nullspace(columns,n):
    # The characters trivial on each column solve a system of binary constraints.
    piv={}
    for c in columns:
        v=sum(1<<j for j in c)
        while v:
            i=(v&-v).bit_length()-1
            if i not in piv:
                piv[i]=v
                break
            v^=piv[i]
    basis=[]
    seq=sorted(piv,reverse=True)
    for a in set(range(n))-piv.keys():
        v=1<<a
        for i in seq:
            if (piv[i]&v).bit_count()%2: v|=1<<i
        basis.append({j for j in range(n) if v>>j&1})
    return basis

def eigval(A):
    m=len(A)
    for sweep in range(60):
        err=0
        for i in range(m):
            for j in range(i):
                w=A[i][j]
                err=max(err,abs(w))
                if abs(w)<1e-12: continue
                a=(A[j][j]-A[i][i])/(2*w)
                t=(1 if a>=0 else -1)/(abs(a)+sqrt(1+a*a))
                c=1/sqrt(1+t*t)
                s=c*t
                A[i][i]-=t*w
                A[j][j]+=t*w
                A[i][j]=A[j][i]=0
                for k in range(m):
                    if k==i or k==j: continue
                    u,v=A[i][k],A[j][k]
                    A[k][i]=A[i][k]=c*u-s*v
                    A[k][j]=A[j][k]=s*u+c*v
        if err<1e-10: return min(A[i][i] for i in range(m))
    raise ArithmeticError

def test(M,l):
    N=l*l*l
    q=dict(T=3,C=1,H=2)[M]
    dim=2*q*N
    O=(0,0,0)
    X,Y,Z=(1,0,0),(0,1,0),(0,0,1)
    def add(a,b): return (a[0]+b[0],a[1]+b[1],a[2]+b[2])
    def times(a,k): return tuple(i*k for i in a)
    def label(j,a): return ((j*l+a[0]%l)*l+a[1]%l)*l+a[2]%l
    space=list(product(range(l),repeat=3))
    def offset(i,d): return label(i//N,add(space[i%N],d))
    def act(table,S):
        res=set()
        for i in S: res^=table[i]
        return res
    def translate(s,d): return {offset(i,d) for i in s}
    def stencil(j,*v):
        res=set()
        for a in v: res^={label(j,a)}
        return res
    def dual(c): return {(i+q*N)%dim for i in c}
    def transpose(rows,n):
        out=[set() for _ in range(n)]
        for j,row in enumerate(rows):
            for i in row: out[i].add(j)
        return out
    if M=='T':
        a=[{(i+1)*N} for i in range(3)]+[stencil(0,O,d) for d in (X,Y,Z)]
        e=[{0},stencil(1,O,(0,-1,0))|stencil(2,O,(0,0,-1)),
           stencil(1,O,(-1,0,0))|stencil(3,O,(0,0,-1)),
           stencil(2,O,(-1,0,0))|stencil(3,O,(0,-1,0))]
        d=stencil(1,O,(-1,0,0))|stencil(2,O,(0,-1,0))|stencil(3,O,(0,0,-1))
        rel=[translate(d,v) for v in space]
        base=[(3,[O,X],[O])]+[(j,[O,X],[O,X]) for j in range(3)]
    elif M=='H':
        f=[O,X,Y,Z]
        g=[O,(1,1,0),(0,1,1),(1,0,1)]
        fb=[times(v,-1) for v in f]
        a=[stencil(0,*f),stencil(0,*g),stencil(1,*[times(v,-1) for v in g]),stencil(1,*fb)]
        e=[{0},{N}]
        rel=[]
        base=[(0,f,[O]),(3,fb,[O])]
    else:
        f=[O,(2,0,0),(1,1,0),(1,-1,0)]
        a=[stencil(0,*f),stencil(0,(1,1,0),(1,-1,0),(1,0,1),(1,0,-1))]
        e=[{0}]
        rel=[]
        base=[(0,f,[O])]
    A=[translate(w,v) for w in a for v in space]
    E=[translate(w,v) for w in e for v in space]
    signs=[act(E,c) for c in A]
    assert all(not act(E,r) for r in rel)
    rows=transpose(signs,len(E))
    assert all(not act(signs,dual(v)) for v in rows)
    # (W)^ann = A^T (ker D^T), ordinary coordinate pairing.
    At=transpose(A,len(E))
    ann=[act(At,v) for v in nullspace(rel,len(E))]
    W=nullspace(ann,dim)
    assert all(not act(signs,w) for w in W)
    assert all(len(dual(w)&v)%2==0 for v in ann for w in ann)
    report=dict(n=dim//2,W=len(W),B=dim-len(W),pool=dim-len(nullspace(rows,dim)))
    options=[]
    maxpeak=maxlen=0
    for j,(p,f,b) in enumerate(base):
        # List the unwrapped path in digit order. Each digit gives one translated copy.
        def path(h):
            for digs in product(f,repeat=h):
                pt=tuple(sum((v[m]<<(h-k-1)) for k,v in enumerate(digs)) for m in range(3))
                for t in b: yield add(pt,t)
        can=[]
        for high in range(1,5):
            for low in range(high):
                left=[times(v,1<<low) for v in f if v!=O]
                right=[times(v,1<<high) for v in f if v!=O]
                residue=stencil(j,*[add(u,v) for u in left for v in right])
                needed=set().union(*(E[k] for k in residue))
                seq=list(path(low))+[add(t,v) for v in left for t in path(high)]
                word=set()
                peak=0
                for pt in seq:
                    word^={label(p,pt)}
                    peak=max(peak,len(act(signs,word)))
                assert act(A,word)==residue^{j*N}
                maxlen=max(maxlen,len(seq))
                maxpeak=max(maxpeak,peak)
                can.append((needed,word))
        for a0 in space:
            options.append([(translate(n,a0),translate(w,a0)) for n,w in can])
    report['maxword']=[maxlen,maxpeak]
    active=[label(0,v) for v in (O,X,(-1,0,0),Y,Z,(0,1,1))]
    def idx(s): return sum(2**k for k,c in enumerate(active) if c in s)
    if l==3:
        masks=[{k for b,k in enumerate(active) if (m>>b)&1} for m in range(64)]
    else:
        masks=[{i for i in range(len(E)) if (i*(73+17*i)+t*(23+13*i))%101<t} for t in (0,1,3,5,7,9,12,18,25,40,60,90)]
    histogram=Counter()
    table=[None]*64
    for m,ret in enumerate(masks):
        choices=[next((k for k,(needs,w) in enumerate(seq) if needs.isdisjoint(ret)),-1) for seq in options]
        if -1 in choices: continue
        r=[seq[k][1] for seq,k in zip(options,choices)]
        ops=[{i}^act(r,u) for i,u in enumerate(A)]
        def audit():
            fixed=nullspace(ops,dim)
            # rank of restriction of fixed characters to W
            restrictions=[{i for i,v in enumerate(W) if len(v&z)%2} for z in fixed]
            return dim-len(fixed),len(W)-len(nullspace(restrictions,len(W)))
        lost=audit()[1] if rel else 0
        ops.extend(act(r,u) for u in rel)
        rk,bad=audit()
        assert bad==0
        histogram[rk,lost]+=1
        assert all(len(rows[i]&u)%2==0 for i in ret for u in ops)
        if l==3: table[m]=(choices[0],ops)
    report.update(count=sum(histogram.values()),ranks=[[*k,v] for k,v in sorted(histogram.items())])
    if l!=3: return report
    twist=set(range(dim//2,dim//2+N))
    assert any(len(twist&w)%2 for w in W)
    def kind(op): return idx(act(signs,op)),len(twist&op)%2
    moves=Counter(kind(op) for i in range(dim//2) for op in ({i},{i+dim//2},{i,i+dim//2}))
    # Add each edge as a symmetric form just once using its two endpoint weights.
    G=[[0.]*64 for _ in range(64)]
    p=[.5**s.bit_count() for s in range(64)]
    for (d,sgn),cnt in moves.items():
        for i in range(64):
            j=i^d
            if j>i:
                z=cnt*(p[i]+p[j])
                G[i][i]+=z/p[i]
                G[j][j]+=z/p[j]
                G[i][j]+=z*(2*sgn-1)/sqrt(p[i]*p[j])
                G[j][i]=G[i][j]
            elif j==i:
                G[i][i]+=4*sgn*cnt
    report['lower_milli_twice']=int(1000*eigval(G))
    # Transform each matrix entry of the mask form from retention bits to sign bits.
    def transform(t):
        for k in range(6):
            b=2**k
            for j in range(64):
                if j&b:
                    u,v=t[j-b],t[j]
                    t[j-b],t[j]=u+3*v,u+v
        return t
    den=transform([int(item is not None) for item in table])
    first=[]
    for k in range(10):
        v=transform([int(bool(item) and item[0]==k) for item in table])[0]
        if v: first.append([k,v])
    pr=[Fraction(u,4**6>>s.bit_count()) for s,u in enumerate(den)]
    response=[Counter(kind(c) for c in item[1]) if item else Counter() for item in table]
    h=[(7*s+3*bin(s).count('1'))%17-8 for s in range(64)]
    rhs=0
    for d,k in set().union(*response):
        z=transform([a[d,k] for a in response])
        rhs+=sum(z[j]*(h[j]+(2*k-1)*h[j^d])**2 for j in range(64))
    lhs=sum(4*v*x*x for x,v in zip(h,den))
    report.update(mass=[str(min(pr)),str(max(pr))],first=first,mask_ratio=str(Fraction(rhs,lhs)))
    return report

if __name__=='__main__':
    print(json.dumps({k+str(l):test(k,l) for k in 'CTH' for l in (5,3)},sort_keys=True,indent=2))

