"""Exhaustive checks of the finite tables, using only the standard library.
python -I -B check_rules.py [broken.json]. Assertions must be enabled.
"""
import sys, json, gzip, runpy
from pathlib import Path
from itertools import product, combinations, zip_longest
from collections import Counter, defaultdict
here=Path(__file__).resolve().parent
rules=runpy.run_path(str(here/'rules.py'))
def load(name):
    return json.loads((here/name).read_text(encoding='utf8'))
def stream(name):
    with gzip.open(here/name,'rt',encoding='ascii') as f:
        for s in f: yield json.loads(s)
code=load('counter.json')
names=rules['heads'](code)
assert __debug__ and len(names)==len(set(names))
assert code==rules['assemble']() and list(code)==list(rules['assemble']())
# Check every instruction and every branch of the arithmetic macros.
def check_counter():
    used=set()
    def need(k,*v):
        assert code[k]==list(v),(k,code[k],v)
        used.add(k)
    def transfer(k,r,s,z):
        need(k,'D',r,z,k+'+')
        need(k+'+','I',s,k)
    def read(k,r,z,o):
        need(k,'D',r,k+'=0',k+'?')
        need(k+'?','D',r,k+'=1',k+'+')
        need(k+'+','I',7,k)
        for i,t in enumerate((z,o)): transfer(k+'='+str(i),7,r,t)
    for b in range(2): need('H'+str(b),'H',b)
    need('start','D',1,'copy','start')
    need('copy','D',0,'restore','copyC')
    need('copyC','I',1,'copyT')
    need('copyT','I',7,'copy')
    transfer('restore',7,0,'index')
    need('index','D',2,'op','skip0')
    for i in range(3): read('skip'+str(i),1,*['skip'+str(i+1)]*2)
    read('skip3',1,'skip4','skip3')
    read('skip4',1,'index','skip4')
    for i,t in enumerate(['H0','H1','L0','L1','R0','R1','popL','popR']):
        bits=f'{i:03b}'[::-1]
        for j in range(3):
            k='op'+bits[:j]
            read(k,1,k+'0' if j<2 else ['H0','H1','L0','L1'][i%4],
                     k+'1' if j<2 else ['R0','R1','popL','popR'][i%4])
        if 2<=i<=5:
            r=3+(i-2)//2
            need(t,'D',r,t+'m',t+'1')
            need(t+'1','I',7,t+'2')
            need(t+'2','I',7,t)
            transfer(t+'m',7,r,t+'b' if i%2 else 'readA')
            if i%2: need(t+'b','I',r,'readA')
        if i>=6: read(t,i-3,'readA','dropA')
    read('dropA',1,'readB','dropA')
    for u in 'AB':
        read('read'+u,1,'start','inc'+u)
        need('inc'+u,'I',2,'read'+u)
    assert used==set(code)
    for k,(op,r,*ts) in code.items():
        assert 0<=r<8 and all(t in code for t in ts)
    print(len(used),'instructions, macro branches and jump targets match structurally.')

def transition(j,x,a):
    h=names[a]
    op,r,*target=code[h[1:]]
    if h[0]=='b':
        return (x,-1,a) if j else (x,0,a if op=='H' else names.index('s'+h[1:]))
    lane=j&7
    if h[0]=='e':
        if lane!=r: return x,-1,a
        if x==0: return
        return 0,0,names.index('b'+target[-1])
    if x==1 or r!=lane: return x,1,a
    if op=='D' and j>=8: return 0,-1,names.index('e'+h[1:])
    return int(op=='I'),0,names.index('b'+target[0])

def verify_rows():
    states=range(1,len(names))
    expected=set()
    for j,x in product(range(16),range(2)):
        expected.add((j,x,0,0,0,x,0))
        for a in states:
            for w,e in [(a,0),(0,-a)]: expected.add((j,x,0,w,e,x,a))
            t=transition(j,x,a)
            if t is None: continue
            y,d,i=t
            w,e,b={-1:(-i,0,0),0:(0,0,i),1:(0,i,0)}[d]
            expected.add((j,x,a,w,e,y,b))
    rows=list(map(tuple,stream('tiles.gz')))
    assert len(rows)==len(expected) and set(rows)==expected
    assert rows==list(rules['rows'](code))
    return rows

def freeze(q):
    return tuple(map(freeze,q)) if isinstance(q,(list,tuple)) else q

def allowed(j,x,a,w,e,y,b,accept,top=False):
    # Independent enumeration by all predecessor/successor status pairs.
    for col,lc,rc in [('L','','LM'),('M','LM','MM'),('M','LM','MR'),
                       ('M','MM','MM'),('M','MM','MR'),('R','MR','')]:
        if (col=='L')!=(j==0) or (lc=='LM')!=(j==1): continue
        if (w and not lc) or (e and not rc): continue
        for row,bot,hi in [('T','MT',''),('B','','BM'),
                           ('M','BM','MM'),('M','MM','MM'),
                           ('M','BM','MT'),('M','MM','MT')]:
            if (row=='T')!=top: continue
            if top and not j and a!=names.index('bH'+str(accept)): continue
            scan=[(0,0,0)]
            if row=='B':
                if a!=(0 if j else names.index('bstart')): continue
                scan=[]
                if rc and x==int(j in (0,8)): scan.append((0,0,int(not j)))
                if not x and j: scan.append((1,1,0))
                if not x and j==8: scan.append((0,1,-1))
            for start,end,p in scan:
                yield ((row,lc,j,start,w) if lc else None,
                       (row,rc,(j+1 if j<15 else 8),end,e) if rc else None,
                       (col,bot,x,a) if bot else None,
                       (col,hi,y,b) if hi else None,p)

def verify_tiles(rows,accept):
    official=iter(rules['tiles'](code,accept,rows))
    records=stream('colors.gz') if accept==1 else None
    n=0
    def groups():
        for row in rows:
            yield list(allowed(*row,accept))
        for j in range(16):
            # Top rows are grouped by phase, not by head value.
            yield [t for x,a in product(range(2),range(len(names)))
                   for t in allowed(j,x,a,0,0,None,None,accept,True)]
    for expected in groups():
        got=[]
        for _ in expected:
            t=next(official)
            if records is not None: assert freeze(next(records))==t
            got.append(t)
            n+=1
        assert Counter(got)==Counter(expected)
    assert next(official,None) is None
    if records is not None: assert next(records,None) is None
    return n


def verify_compiler(tab,n):
    d=tab['selector_bits']
    assert 2**(d-1)<=10**8*(n+1)<2**d
    assert tab['count']==n and tab['scale_bits']==max(d+1,626)
    assert tab['dummy']=='private' and tab['base']==[[1,[],['private']]]
    for key,fields in [('tile',['selector']),('mark',['selector','spin'])]:
        assert tab[key]==[[1,fields,['ports']],[-1,fields,['private']]]
    assert tab['bond']==[[1,[['bond_product',1]],[]]]
    assert tab['mono']==[[1,[['box',s],['data',1]],[]] for s in (-1,1)]
    assert tab['arities']==dict(selector=d,box=625,spin=1,data=1,bond_product=1)
    assert tab['offsets']==dict(W=[-1,0,0,0],E=[0]*4,S=[0,-1,0,0],N=[0]*4,
                                start=[0]*4,delimiter=['-n',0,0,0])
    assert list(map(tuple,tab['box']))==list(product(range(-2,3),repeat=4))
    # All 8 rows and every oriented face in the radius-two block.
    keys=[]
    for op,typ,slots,neg,pos in tab['checks']:
        keys.append(tuple(typ))
        assert pos=='A' and (op,neg)==(('X','A') if len(typ)==1 else ('Z','B'))
        test=[]
        for face in combinations(range(4),2):
            if not (set(typ)<set(face) or set(face)<set(typ)): continue
            i,=set(face)^set(typ)
            for u in tab['box']:
                if any(v for j,v in enumerate(u) if j!=i): continue
                if u[i] in (0,1 if op=='Z' else -1): test.append((face,tuple(u)))
        assert len(test)==6 and set(map(freeze,slots))==set(test)
    assert keys==[t for a in (1,3) for t in combinations(range(4),a)]
    # Product parity at all offsets for each row pair, both routings.
    for i in tab['checks'][:4]:
        for z in tab['checks'][4:]:
            cnt=Counter(tuple(x-y for x,y in zip(u,v))
                        for f,u in i[2] for g,v in z[2] if f==g)
            assert all(not (b%2) for b in cnt.values())
    # Every selector row. Dummies are the single interval [n,2**d).
    for j,tile in enumerate(stream('colors.gz')):
        l=tile[-1]
        for favor in ((1,-1) if l==1 else (-1,)):
            u,v=rules['blocks'](tab,j,tile,favor)
            assert u[0]==1 and v[0]==-1 and v[2]==['private'] and u[1]==v[1]
            assert len(u[1])==d+(l==1)
            assert all(k=='bit'+str(i) and s in (-1,1)
                       for i,(k,s) in enumerate(u[1][:d]))
            assert j==sum(2**i for i,(_,s) in enumerate(u[1][:d]) if s<0)
            if l==1: assert u[1][-1]==('spin',favor)
            assert u[2]==[(a,x) for a,x in zip('WESN',tile) if x is not None]+(
                 {0:[],1:['start'],-1:['delimiter']}[l])
    # Output zero differs only in the top left return head.
    h0=names.index('bH0')
    h1=names.index('bH1')
    f=rules['tiles'](code,0,rules['rows'](code))
    for w,e,s,t,l in stream('colors.gz'):
        if s and s[:2]==['L','MT']:
            assert s[3]==h1
            s[3]=h0
        assert freeze((w,e,s,t,l))==next(f)
    assert next(f,None) is None
    # Probe both choices at each position of the factored table, with
    # all other tests omitted or all included. Use the same coefficient
    # routine as the iterator, including the signs of homogeneous boxes.
    from math import prod
    for size in (0,1,d,d+1,626):
        scale=1<<(626-size)
        for sign in (-1,1):
            vals=[1 if j%2 else -1 for j in range(size)]
            if size==626: vals=[sign]*625+[1]
            def term(mask):
                tests=list(enumerate(vals))
                s,w,mult=rules['subset_term'](sign,tests,['w'],626,mask)
                chosen=[j for j in range(size) if mask & (1<<j)]
                assert (s,w,mult)==(sign*prod(vals[j] for j in chosen),['w']+chosen,scale)
                return s*mult
            full=(1<<size)-1
            term(full)
            assert next(rules['expand'](sign,list(enumerate(vals)),['w'],626))==(sign,['w'],scale)
            for index in range(size):
                old=vals[index]
                for z in (-1,1):
                    vals[index]=z
                    for mask in {0,full^(1<<index)}:
                        off=term(mask)
                        on=term(mask|(1<<index))
                        for x in (-1,1):
                            assert off+x*on==(2*off if z==x else 0)
                vals[index]=old
    # Exhaust the small products and test omission of a scalar.
    assert list(rules['expand'](1,[('bond',1)],[],626))==[(1,['bond'],1<<625)]
    for k in (1,2,3):
        for vals in product([-1,1],repeat=k):
            for s in (-1,1):
                terms=list(rules['expand'](s,list(enumerate(vals)),['w'],k))
                for x in product([-1,1],repeat=k):
                    y=sum(c*mult*(-1)**sum(x[i]<0 for i in w[1:])
                          for c,w,mult in terms)
                    assert y==(s*(1<<k) if x==vals else 0)
    # All labeled words of up to three bottom runs of width at most 19,
    # including starts arriving at another rectangle's delimiter.
    for count in range(1,4):
        for parts in product([(w,a) for w in range(9,20) for a in (8,16) if a<w],repeat=count):
            starts=[]; delimiters=[]; p=0
            for w,a in parts:
                starts.append(p); delimiters.append(p+a); p+=w
            for offset in range(1,21):
                matched=sorted(i+offset for i in starts)==sorted(delimiters)
                assert matched==all(a==offset for w,a in parts)
    print('Selector, color, Walsh factors, CSS incidences and bottom-run tests passed.')

pairs=runpy.run_path(str(here/'ranks.py'))
def check_pair(table):
    pairs['pair'](table['plus'],table['minus'])

def main():
    if not __debug__: raise ValueError('enable assertions')
    tab=load('compiled.json')
    if len(sys.argv)>1:
        tab.update(load(sys.argv[1]))
    check_counter()
    assert len(code)==152 and len(names)==383
    rows=verify_rows()
    assert len(rows)==36544
    n=verify_tiles(rows,1)
    assert n==435686
    assert n==verify_tiles(rows,0)
    print(len(rows),'transition rows and',n,'tiles for each acceptance bit.')
    verify_compiler(tab,n)
    check_pair(tab)
    assert tab==rules['table'](n),'compiled table differs from the rule'
    try: check_pair({**tab,**load('broken.json')})
    except pairs['PairError'] as error:
        if str(error)!='wrong product of negative Pauli triple': raise
        print('Rejected the broken negative triple.')
    else: raise ValueError('broken example passed')
if __name__=='__main__': main()
