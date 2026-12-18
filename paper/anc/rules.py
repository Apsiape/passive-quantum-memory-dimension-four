"""Finite program, Wang tiles and factored Walsh tables. Python 3.11+.
Generate with python -I -B rules.py in a directory containing this file.
The file tiles.gz is newline-delimited JSON using deterministic gzip.
"""
from itertools import product
from pathlib import Path
import gzip, json

HERE=Path(__file__).resolve().parent
P,C,I,L,R,A,B,T=range(8)

def assemble():
    # D r,z,s branches to z at zero, otherwise subtracts one and jumps to s.
    code={}
    def add(label,op,*args):
        assert label not in code
        code[label]=[op,*args]
    def inc(k,r,t): add(k,'I',r,t)
    def dec(k,r,z,t): add(k,'D',r,z,t)
    def take(k,r,dest):
        dec(k,r,dest,k)
    def move(k,r,s,dest):
        dec(k,r,dest,k+'+')
        inc(k+'+',s,k)
    def pop(k,r,zero,one):
        dec(k,r,k+'=0',k+'?')
        dec(k+'?',r,k+'=1',k+'+')
        inc(k+'+',T,k)
        move(k+'=0',T,r,zero)
        move(k+'=1',T,r,one)
    def push(k,r,bit,dest):
        dec(k,r,k+'m',k+'1')
        inc(k+'1',T,k+'2')
        inc(k+'2',T,k)
        move(k+'m',T,r,k+'b' if bit else dest)
        if bit: inc(k+'b',r,dest)
    add('H0','H',0)
    add('H1','H',1)
    # At dispatch C contains a suffix that can be discarded.
    take('start',C,'copy')
    dec('copy',P,'restore','copyC')
    inc('copyC',C,'copyT')
    inc('copyT',T,'copy')
    move('restore',T,P,'index')
    dec('index',I,'op','skip0')
    for j in range(3):
        q='skip'+str(j+1)
        pop('skip'+str(j),C,q,q)
    pop('skip3',C,'skip4','skip3')
    pop('skip4',C,'index','skip4')
    # Low-order bits first.
    for n in range(3):
        for w in product('01',repeat=n):
            k='op'+''.join(w)
            def child(bit):
                seq=k[2:]+bit
                return 'op'+seq if n<2 else ['H0','H1','L0','L1','R0','R1','popL','popR'][int(seq[::-1],2)]
            pop(k,C,child('0'),child('1'))
    for r,c in [(L,'L'),(R,'R')]:
        for b in (0,1):
            push(c+str(b),r,b,'readA')
        pop('pop'+c,r,'readA','dropA')
    pop('readA',C,'start','incA')
    inc('incA',I,'readA')
    pop('dropA',C,'readB','dropA')
    pop('readB',C,'start','incB')
    inc('incB',I,'readB')
    return code

def heads(code):
    return ['.']+['b'+k for k in code]+['s'+k for k in code if code[k][0]!='H']+[
        'e'+k for k in code if code[k][0]=='D']

def update(code,j,h,x):
    # Column tag j in 0..15. 8..15 repeat. Directions -1,0,1.
    mode,k=h[0],h[1:]
    op,r,*dst=code[k]
    if mode=='b':
        if j: return x,-1,h
        return x,0,h if op=='H' else 's'+k
    if mode=='e':
        if j%8!=r: return x,-1,h
        if not x: return None
        return 0,0,'b'+dst[1]
    if j%8!=r or x: return x,1,h
    if op=='I': return 1,0,'b'+dst[0]
    if j<8: return 0,0,'b'+dst[0]
    return x,-1,'e'+k

def rows(code):
    names=heads(code)
    idx={n:i for i,n in enumerate(names)}
    # j, bit, old head, west message, east message, next bit, next head
    for j,x in product(range(16),range(2)):
        yield (j,x,0,0,0,x,0)
        for a,h in enumerate(names[1:],1):
            yield (j,x,0,a,0,x,a)
            yield (j,x,0,0,-a,x,a)
            t=update(code,j,h,x)
            if t:
                y,d,k=t
                b=idx[k]
                yield (j,x,a,-b if d<0 else 0,b if d>0 else 0,y,b if d==0 else 0)

def horizontal(j):
    # Columns carry a common phase, left iff j=0. At j=8 two
    # preceding phases have the same successor and the same west color.
    if j==0: yield 'L',None,'LM'
    else:
        for t in ('MM','MR'):
            yield 'M','LM' if j==1 else 'MM',t
        if j!=1: yield 'R','MR',None

def vertical():
    yield 'B',None,'BM'
    for p,q in product(('BM','MM'),('MM','MT')):
        yield 'M',p,q
    yield 'T','MT',None

def scans(v,c,j,b,a,initial):
    if v!='B':
        yield 0,0,0
    elif a==(initial if c=='L' else 0):
        if c!='R' and b==int(j%8==0):
            yield 0,0,1 if c=='L' else 0
        if j==8 and b==0: yield 0,1,-1
        if j and b==0: yield 1,1,0

def tiles(code,accept,stream):
    # west, east, south, north, long port (+ start, - delimiter).
    # None is the unique blank. Counts as a separate tile per row.
    names=heads(code)
    a0=names.index('bstart')
    ah=names.index('bH'+str(accept))
    for j,x,a,w,e,y,b in stream:
        for c,left,right in horizontal(j):
            if (left is None and w) or (right is None and e): continue
            for v,down,up in vertical():
                if v=='T': continue
                for z,t,l in scans(v,c,j,x,a,a0):
                    yield (None if not left else (v,left,j,z,w),
                           None if not right else (v,right,8 if j==15 else j+1,t,e),
                           None if not down else (c,down,x,a),(c,up,y,b),l)
    for j in range(16):
        for c,left,right in horizontal(j):
            for x,a in product(range(2),range(len(names))):
                if c=='L' and a!=ah: continue
                yield (None if not left else ('T',left,j,0,0),
                       None if not right else ('T',right,8 if j==15 else j+1,0,0),
                       (c,'MT',x,a),None,0)


def boxes():
    # Four-dimensional checks at the origin. A slot is (orientation, anchor).
    from itertools import combinations
    axes=range(4)
    unit=lambda i,s: [s*int(i==j) for j in axes]
    for i in axes:
        slots=[[sorted([i,j]),u] for j in axes if j!=i
               for u in ([0]*4,unit(j,-1))]
        yield ['X',[i],slots,'A','A']
    for cube in combinations(axes,3):
        slots=[[[j for j in cube if j!=i],u] for i in cube
               for u in ([0]*4,unit(i,1))]
        yield ['Z',list(cube),slots,'B','A']

def table(t):
    d=(10**8*(t+1)).bit_length()
    m=max(d+1,626)
    # A block [e,tests,word] represents sign e, the ordered list of
    # sign tests (variable,value), and the remaining Weyl monomial.
    # Tests double to constant and variable choices, see expand().
    return dict(count=t, selector_bits=d, scale_bits=m, dummy='private',
        base=[ [1,[],['private']] ],
        tile=[ [1,['selector'],['ports']],[-1,['selector'],['private']] ],
        mark=[ [1,['selector','spin'],['ports']],[-1,['selector','spin'],['private']] ],
        bond=[[1,[['bond_product',1]],[]]],
        mono=[ [1,[['box',s],['data',1]],[]] for s in [-1,1] ],
        box=list(map(list,product(range(-2,3),repeat=4))),
        checks=list(boxes()), plus=['ZI','IZ','ZZ'],minus=['XX','ZZ','YY'],
        offsets={'W':[-1,0,0,0],'E':[0]*4,'S':[0,-1,0,0],
                 'N':[0]*4,'delimiter':['-n',0,0,0],'start':[0]*4},
        arities={'selector':d,'spin':1,'box':625,'data':1,'bond_product':1})

def subset_term(sign,tests,word,m,mask):
    """One coefficient of the factored table, before dropping constants."""
    s=sign
    w=list(word)
    for i,(label,z) in enumerate(tests):
        if mask>>i&1:
            s*=z
            w.append(label)
    return s,w,1<<(m-len(tests))

def expand(sign,tests,word,m):
    # Each multiplicity denotes that many separate pairs.
    for mask in range(1<<len(tests)):
        term=subset_term(sign,tests,word,m,mask)
        if term[1]: yield term

def blocks(tab,index,tile,favor=-1):
    w,e,s,n,port=tile
    arguments={'selector':[('bit'+str(i),1-2*((index>>i)&1))
                           for i in range(tab['selector_bits'])],
               'spin':[('spin',favor)]}
    terms=[(k,c) for k,c in zip('WESN',(w,e,s,n)) if c is not None]
    if port: terms.append('start' if port==1 else 'delimiter')
    for sign,tests,word in tab['mark' if port==1 else 'tile']:
        yield sign,[item for kind in tests for item in arguments[kind]],terms if word==['ports'] else word

def generate():
    code=assemble()
    (HERE/'counter.json').write_text(json.dumps(code,indent=1)+'\n',encoding='utf8',newline='\n')
    with gzip.GzipFile(str(HERE/'tiles.gz'),'wb',mtime=0) as f:
        for row in rows(code):
            f.write((json.dumps(row,separators=(',',':'))+'\n').encode())
    n=0
    with gzip.GzipFile(str(HERE/'colors.gz'),'wb',mtime=0,compresslevel=5) as f:
        for tile in tiles(code,1,rows(code)):
            f.write((json.dumps(tile,separators=(',',':'))+'\n').encode())
            n+=1
    tab=table(n)
    (HERE/'compiled.json').write_text(json.dumps(tab,separators=(',',':'))+'\n',encoding='utf8',newline='\n')
    broken=dict(tab,minus=['XX','ZZ','ZZ'])
    (HERE/'broken.json').write_text(json.dumps({'minus':broken['minus']})+'\n',encoding='utf8',newline='\n')
    print('instructions',len(code),'head values',len(heads(code)),'local rows',
          sum(1 for _ in rows(code)),'tiles',n,'selector bits',tab['selector_bits'])
if __name__=='__main__': generate()
