"""Physical incidence, packed GF(2), literal prefix checks and exact forms."""
from itertools import product, combinations
from fractions import Fraction
from collections import Counter, defaultdict
import json

def bits(u):
    while u:
        a=u&-u
        yield a.bit_length()-1
        u-=a

def apply(cols,u):
    a=0
    for j in bits(u):
        a^=cols[j]
    return a

def reduce_cols(cols):
    p={}
    ker=[]
    for j,x in enumerate(cols):
        a=1<<j
        while x:
            i=x.bit_length()-1
            if i not in p:
                p[i]=x,a
                break
            b,c=p[i]
            x^=b
            a^=c
        if not x: ker.append(a)
    return len(p),ker

def rank(cols):
    return reduce_cols(cols)[0]

def exact_threshold(A,w):
    # Bareiss determinants, all leading principal minors of 1000*A - t*diag(w).
    def pd(t):
        a=[[1000*x for x in row] for row in A]
        for i,u in enumerate(w): a[i][i]-=t*u
        prev=1
        for i in range(len(a)):
            u=a[i][i]
            if u<=0: return False
            for j in range(i+1,len(a)):
                for k in range(i+1,j+1):
                    z=a[j][k]*u-a[j][i]*a[k][i]
                    a[j][k],r=divmod(z,prev)
                    assert not r
            prev=u
        return True
    lo,hi=0,1
    assert pd(0)
    while pd(hi): lo,hi=hi,hi*2
    while hi-lo>1:
        t=(lo+hi)//2
        if pd(t): lo=t
        else: hi=t
    return lo

def run(kind,L):
    q={'H':2,'T':3,'C':1}[kind]
    N=L**3
    n=N*q
    origin=(0,0,0)
    axes=[(1,0,0),(0,1,0),(0,0,1)]
    x,y,z=axes
    def plus(a,b): return tuple((v+w)%L for v,w in zip(a,b))
    def scale(k,a): return tuple((k*v)%L for v in a)
    def loc(a): return (a[0]*L+a[1])*L+a[2]
    grid=list(product(range(L),repeat=3))
    def pos(j,a): return j*N+loc(a)
    def u(j,a): return 1<<pos(j,a)
    def shift(w,a):
        return sum(u(j//N,plus(a,grid[j%N])) for j in bits(w))
    def flip(w): return (w>>n)^((w&((1<<n)-1))<<n)
    def pair(w,v): return (flip(w)&v).bit_count()%2
    # Actual X/Z checks. X-errors on the first qubit flip f translated Z-checks.
    if kind=='H':
        f=[origin]+axes
        g=[origin]+[plus(a,b) for a,b in combinations(axes,2)]
        checks=[sum(u(2,scale(-1,a))+u(3,scale(-1,b)) for a,b in zip(f,g)),
                sum(u(0,b)+u(1,a) for a,b in zip(f,g))]
        seeds=[(f,[1]),([scale(-1,a) for a in f],[u(3,origin)])]
    elif kind=='C':
        f=[origin,scale(2,x),plus(x,y),plus(x,scale(-1,y))]
        g=[plus(x,scale(k,a)) for a in (y,z) for k in [-1,1]]
        checks=[sum(u(1,scale(-1,a))+u(0,scale(-1,b)) for a,b in zip(f,g))]
        seeds=[(f,[1])]
    else:
        checks=[sum(u(i,origin)+u(i,scale(-1,a)) for i,a in enumerate(axes))]
        for i,j in combinations(range(3),2):
            checks.append(u(q+i,origin)^u(q+j,origin)^u(q+i,axes[j])^u(q+j,axes[i]))
        seeds=[([origin,x],[u(q,origin)])]+[([origin,x],[u(i,origin),u(i,x)]) for i in range(q)]
    pool=[shift(w,a) for w in checks for a in grid]
    assert all(pair(v,w)==0 for v in pool for w in pool)
    signs=[sum((pair(1<<i,w)<<j) for j,w in enumerate(pool)) for i in range(2*n)]
    if kind=='T':
        A=[1<<(N+j) for j in range(n)]+[w% (1<<N) for w in signs[n:]]
        D=[v<<N for v in pool[:N]]
        ev=[1<<j for j in range(N)]+signs[:n]
    else:
        A=signs[:]
        D=[]
        ev=[1<<j for j in range(len(pool))]
    assert all(apply(ev,a)==b for a,b in zip(A,signs))
    rnk,ker=reduce_cols(A+D)
    W=[a% (1<<(2*n)) for a in ker if a% (1<<(2*n))]
    # dual complement via syzygies of the symplectic constraint rows
    _,B=reduce_cols([sum(pair(1<<j,w)<<k for k,w in enumerate(W)) for j in range(2*n)])
    assert rank(B+W)==rank(W) and rank(B+pool)==len(B)
    p=(1<<N)-1
    assert pair(p,p<<n)==1 and not apply(signs,p) and not apply(A,p<<n)
    # Last assertion uses virtual vertex incidence for the toric Z-cycle.
    report=dict(n=n,pool=rank(pool),W=rank(W),B=len(B))
    opts=[]
    cost=[]
    for tag,(directions,v0) in enumerate(seeds):
        words=[v0]
        for j in range(4):
            words.append([shift(w,scale(2**j,b)) for b in directions for w in words[-1]])
        base=[]
        for j in range(1,5):
            for i in range(j):
                word=words[i]+[shift(w,scale(2**i,b)) for b in directions[1:] for w in words[j]]
                res=0
                for a in directions[1:]:
                    for b in directions[1:]:
                        res^=u(tag,plus(scale(2**i,a),scale(2**j,b)))
                full=0
                for index in bits(res): full|=ev[index]
                w=peak=sy=0
                for letter in word:
                    w^=letter
                    sy^=apply(signs,letter)
                    peak=max(peak,sy.bit_count())
                assert sy==apply(ev,u(tag,origin)^res)
                base.append((full,w,j))
                cost.append((len(word),peak))
        for a in grid:
            opts.append([(shift(h,a),shift(w,a),j) for h,w,j in base])
    report['maxword']=[max(c) for c in zip(*cost)]
    active=[loc(a) for a in [origin,x,scale(-1,x),y,z,plus(y,z)]]
    good={}
    hist=Counter()
    if L==3:
        masks=[sum(1<<active[i] for i in range(6) if m>>i&1) for m in range(64)]
    else:
        masks=[sum(1<<i for i in range(len(pool)) if ((i*73+17*i*i+23*t+13*i*t)%101)<t) for t in (0,1,3,5,7,9,12,18,25,40,60,90)]
    for m,keep in enumerate(masks):
        selected=[]
        for choices in opts:
            hit=next((k for k,(h,w,j) in enumerate(choices) if not keep&h),None)
            if hit is None: break
            selected.append(hit)
        if len(selected)!=len(ev): continue
        R=[v[h][1] for v,h in zip(opts,selected)]
        cols=[(1<<j)^apply(R,a) for j,a in enumerate(A)]+[apply(R,d) for d in D]
        assert all(not apply(signs,c)&keep for c in cols)
        r=rank(cols)
        assert rank(cols+W)==r
        defect=rank(cols[:2*n]+W)-rank(cols[:2*n])
        hist[(r,defect)]+=1
        good[m]=(cols,selected[0])
    report['count']=len(good)
    report['ranks']=[list(k)+[v] for k,v in sorted(hist.items())]
    if L==5: return report
    def small(w): return sum(((w>>j)&1)<<i for i,j in enumerate(active))
    assert rank([small(s) for s in signs])==6
    # A test vector in the nontrivial character space P h(signs).
    h=[(7*s+3*s.bit_count())%17-8 for s in range(64)]
    wt=[2**(6-s.bit_count()) for s in range(64)]
    form=[[0]*64 for _ in range(64)]
    for i in range(n):
        for w in [1<<i,1<<(i+n),(1<<i)^(1<<(i+n))]:
            toggle=small(apply(signs,w))
            chi=(-1)**pair(p,w)
            for s in range(64):
                t=s^toggle
                # 2 * Gibbs-weighted normalized Pauli commutators
                form[s][s]+=wt[s]
                form[t][t]+=wt[s]
                form[s][t]-=chi*wt[s]
                form[t][s]-=chi*wt[s]
    report['lower_milli_twice']=exact_threshold(form,wt)
    pr=[]
    first=defaultdict(int)
    stats=Counter()
    for m,(cols,k) in good.items():
        stats[m]=Counter((small(apply(signs,c)),(-1)**pair(c,p)) for c in cols)
    left=right=0
    for s in range(64):
        mass=0
        for m,(cols,k) in good.items():
            u0=3**((m&~s).bit_count())
            mass+=u0
            if s==0: first[k]+=u0
            r=sum(v*(h[s]-a*h[s^b])**2 for (b,a),v in stats[m].items())
            lhs=4*h[s]**2
            left+=u0*lhs
            right+=u0*r
        pr.append(Fraction(mass,64*wt[s]))
    assert left<=right and good
    report.update(mass=[str(min(pr)),str(max(pr))],first=sorted(first.items()),mask_ratio=str(Fraction(right,left)))
    return report

if __name__=='__main__':
    data={k+str(L):run(k,L) for L in [3,5] for k in 'HTC'}
    print(json.dumps(data,sort_keys=True,indent=2))

