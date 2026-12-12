"""Exact graph certificate verifier. Python 3.10+ and the adjacent C11 enumerator.

The discovery code and saved optimization data are not used.
Bit i*(i-1)//2+j represents edge (i,j) for i>j. Vertex numbers start at 0.
All weighted calculations use Python integers.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial
from pathlib import Path
from array import array
import json
import subprocess
import sys

if not __debug__:
    raise SystemExit('Run without -O')
here = Path(__file__).resolve().parent
EXPECTED = (1,1,2,4,10,27,90,362,1753,9392,48008,175693,272961,64517,1486,26,0)
FOUR = ['0000','0011','0112','0222','1113','1111','1122','1223','2233','3333']
FIVE = [0,1,3,7,11,12,13,15,31,63,75,76,77,79,86,87,95,116,117,119,127,223,235,236,239,255,511]

def read(file):
    c=json.loads(Path(file).read_text())
    assert set(c)=={'window','order','pools','terms'} and c['window']==8
    assert type(c['order'])==int and c['order']>=8
    assert set(c['pools'])=={'2','3'}
    for tag,q in c['pools'].items():
        assert len(q)==(45 if tag=='2' else 18) and all(type(v)==int for v in q)
    for w,kind,r,m,k,flag,q in c['terms']:
        assert all(type(a)==int for a in (w,r,m,k))
        assert kind=='square' and w>0 and 0<=r<=6 and 0<=m<1<<comb(r,2)
        assert r+2*k<=7 or (r,k)==(6,1)
        assert ((flag=='links' and k==1) or (flag=='pair' and k==2) or
                (flag=='edges' and (r,k)==(0,3)) or (flag=='triple' and (r,k)==(1,3)))
        assert type(q)==list and all(type(v)==int for v in q)
        assert len(q)=={'links':1<<r, 'pair':2*comb((1<<r)+1,2), 'edges':4, 'triple':20}[flag]
    return c

def check_local(certs):
    """The C companion generates each common-neighbour graph, beginning at order zero."""
    p=subprocess.Popen([str(here/'enumerate'),'--stream'],stdout=subprocess.PIPE)
    minima=[[None,None] for c in certs]
    seen=[0]*17
    extra=0
    with p.stdout:
        for row in p.stdout:
            v=list(map(int,row.split()))
            assert len(v)==45 and v[0]==1 and all(i>=0 for i in v)
            n=v[1]
            assert 0<=n<=15
            for k,(a,b) in enumerate(((0,1),(1,2),(2,4),(4,8),(8,18),(18,45))):
                assert sum(v[a:b])==comb(n,k)
            seen[n]+=1
            if v[4]==0:
                extra+=1
            for i,c in enumerate(certs):
                for j in range(1 if v[4] else 2):
                    q=c['pools'][str(j+2)]
                    value=sum(a*b for a,b in zip(q,v))
                    assert value>=0,(c['order'],j+2,v,value)
                    if minima[i][j] is None or value<minima[i][j]:
                        minima[i][j]=value
    assert p.wait()==0 and tuple(seen)==EXPECTED and extra==60
    print('Local check passed.',sum(seen),'pair graphs,',extra,'triple graphs. Lower margins',minima,flush=True)

def edge(i,j):
    return max(i,j)*(max(i,j)-1)//2+min(i,j)

def graph(m,n):
    return [[(m>>edge(i,j))&1 if i!=j else 0 for j in range(n)] for i in range(n)]

def induced(g,V):
    return sum(g[x][y]<<edge(a,b) for (a,x),(b,y) in combinations(enumerate(V),2))

def regular_six(g):
    for V in combinations(range(7),6):
        if len({sum(g[i][j] for j in V) for i in V})==1:
            return True
    return False

def signature(g,X,root):
    deg=[sum(g[i][j] for j in X) for i in X]
    return sum(deg)//2, sum(g[root][i] for i in X), sum(d*g[root][i] for d,i in zip(deg,X))

TRIPLES=sorted({signature(graph(m,4),(1,2,3),0) for m in range(64)})
assert len(TRIPLES)==20
PAIRS={r:{p:i for i,p in enumerate(combinations_with_replacement(range(1<<r),2))} for r in range(4)}

def lookup_five():
    result={}
    for i,m in enumerate(FIVE):
        g=graph(m,5)
        for order in permutations(range(5)):
            label=induced(g,order)
            assert label>=m and result.setdefault(label,i+18)==i+18
    return result
SHAPE=lookup_five()

def local_index(g,V):
    if len(V)<2:
        return len(V)
    if len(V)<4:
        return (2 if len(V)==2 else 4)+sum(g[i][j] for i,j in combinations(V,2))
    if len(V)==4:
        deg=sorted(sum(g[i][j] for j in V) for i in V)
        return 8+FOUR.index(''.join(map(str,deg)))
    return SHAPE[induced(g,V)]

def flag_index(g,R,A,flag):
    if flag=='triple':
        return TRIPLES.index(signature(g,A,R[0]))
    if flag=='edges':
        return sum(g[i][j] for i,j in combinations(A,2))
    links=[sum(g[u][v]<<j for j,v in enumerate(R)) for u in A]
    if flag=='links':
        return links[0]
    return 2*PAIRS[len(R)][tuple(sorted(links))]+g[A[0]][A[1]]

def tables(c):
    """Combine positive multiples of outer products. This only rearranges additions."""
    small=defaultdict(dict)
    large={}
    for w,kind,r,m,k,flag,q in c['terms']:
        d=len(q)
        storage=large if r==6 else small[r,k,flag]
        if m not in storage:
            storage[m]=[[0]*d for i in range(d)]
        M=storage[m]
        for i,x in enumerate(q):
            for j,y in enumerate(q):
                M[i][j]+=w*x*y
    return small,large

def square_plan(n,small):
    """For fixed ordered roots and k-sets A and B meeting in j vertices,
    the free orderings are those of A minus B, the intersection, B minus A
    and the unused vertices. Include the binomials in equation (1)."""
    plan=[]
    V=set(range(7))
    for (r,k,flag),by_mask in small.items():
        positions=list(combinations(range(7-r),k))
        overlaps=[]
        for a,A in enumerate(positions):
            for b,B in enumerate(positions[:a+1]):
                j=len(set(A)&set(B))
                count=factorial(k-j)**2*factorial(j)*factorial(7-r-2*k+j)
                factor=comb(k,j)*comb(n-r-k,k-j)
                overlaps.append((a,b,count*factor*(1 if a==b else 2)))
        for roots in permutations(range(7),r):
            rest=sorted(V-set(roots))
            sets=[tuple(rest[i] for i in P) for P in positions]
            plan.append((roots,sets,by_mask,flag,overlaps))
    return plan

def sum_seven(g,c,plan):
    """Sum over 7! orderings of this graph. Its complement is handled separately."""
    n=c['order']
    total=0
    for R,sets,by_mask,flag,overlaps in plan:
        M=by_mask.get(induced(g,R))
        if M is None:
            continue
        idx=[flag_index(g,R,A,flag) for A in sets]
        total+=sum(coeff*M[idx[a]][idx[b]] for a,b,coeff in overlaps)
    for t in (2,3):
        q=c['pools'][str(t)]
        for R in combinations(range(7),t):
            if any(g[i][j] for i,j in combinations(R,2)):
                continue
            J=[v for v in range(7) if all(g[v][i] for i in R)]
            for k in range(len(J)+1):
                # All t! orders of the independent roots have the same contribution.
                count=factorial(t)*factorial(k)*factorial(7-t-k)
                total+=count*comb(n-t,k)*sum(q[local_index(g,S)] for S in combinations(J,k))
    return total

def permute_table(order):
    """Precompute a seven-vertex relabelling, splitting the 21 bits into thirds."""
    target=[0]*21
    for i in range(7):
        for j in range(i):
            target[edge(order[i],order[j])]=1<<edge(i,j)
    return [[sum(target[offset+j] for j in range(7) if x>>j&1) for x in range(128)]
            for offset in (0,7,14)]

def prefixes(c,small):
    """Partition all 2^21 masks under a cycle, a transposition and the complement."""
    plan=square_plan(c['order'],small)
    limit=1<<21
    owner=array('h',[-2])*limit
    reps=[]
    values=[]
    labelled=0
    a0,a1,a2=permute_table([1,0,2,3,4,5,6])
    b0,b1,b2=permute_table([1,2,3,4,5,6,0])
    for m in range(limit):
        if owner[m]!=-2:
            continue
        g=graph(m,7)
        bad=regular_six(g)
        label=-1 if bad else len(reps)
        owner[m]=label
        orbit=[m]
        for x in orbit:
            i=x&127
            j=(x>>7)&127
            k=x>>14
            for y in (x^(limit-1),a0[i]|a1[j]|a2[k],b0[i]|b1[j]|b2[k]):
                if owner[y]==-2:
                    owner[y]=label
                    orbit.append(y)
                else:
                    assert owner[y]==label
        if bad:
            continue
        labelled+=len(orbit)
        reps.append(m)
        values.append(sum_seven(g,c,plan)+sum_seven(graph(m^(limit-1),7),c,plan))
    assert len(reps)==482 and labelled==2026870 and -2 not in owner
    print('Prefixes.',len(reps),'classes.',labelled,'labelled graphs.',flush=True)
    return reps,owner,values

def six_root_sums(n,large):
    """For each six-vertex labelling, sum over all root orders, both choices
    of which extra vertex comes first and both orientations of the graph.
    The complement swaps a link mask a with 63-a. A six-vertex graph has
    15 possible edges, so it cannot be isomorphic to its complement."""
    relabel={}
    kernels={}
    perm=list(permutations(range(6)))
    linkmaps={p:tuple(sum(((x>>i)&1)<<p[i] for i in range(6)) for x in range(64)) for p in perm}
    for m,M in large.items():
        g=graph(m,6)
        sym=[]
        for p in perm:
            h=induced(g,p)
            if h==m:
                sym.append(linkmaps[p])
            for target,flip in ((h,0),(h^32767,63)):
                assert target not in relabel or relabel[target][0]==m
                relabel[target]=(m,linkmaps[p],flip)
        K=[]
        for i in range(64):
            row=[]
            for j in range(64):
                z=0
                for F in sym:
                    a,b=F[i],F[j]
                    z+=M[a][a]+M[b][b]+2*(n-7)*M[a][b]
                row.append(z)
            K.append(row)
        kernels[m]=K
    return relabel,kernels

def check_eight(c):
    """Try every one-vertex extension of each seven-vertex representative.
    Count scores on each eight-vertex graph over exactly 2*8! choices."""
    small,large=tables(c)
    reps,owner,values=prefixes(c,small)
    relabel,kernels=six_root_sums(c['order'],large)
    chosen=[(i,j,tuple(k for k in range(8) if k!=i and k!=j)) for i,j in combinations(range(8),2)]
    nvalid=0
    worst=None
    digest=sha256()
    for rep in reps:
        for x in range(128):
            g=graph(rep|(x<<21),8)
            ids=[owner[induced(g,V)] for V in combinations(range(8),7)]
            if -1 in ids:
                continue
            # Each of the 8 choices of the last position contributes one
            # prefix sum over 7! permutations and both orientations.
            value=sum(values[h] for h in ids)
            for i,j,R in chosen:
                mapping=relabel.get(induced(g,R))
                if mapping is None:
                    continue
                m,L,flip=mapping
                a=sum(g[i][v]<<b for b,v in enumerate(R))
                b=sum(g[j][v]<<u for u,v in enumerate(R))
                value+=kernels[m][L[a]^flip][L[b]^flip]
            assert value<0,(rep,x,value)
            nvalid+=1
            if worst is None or value>worst:
                worst=value
            digest.update((str(value)+'\n').encode())
    assert nvalid==56926
    print(c['order'],'vertices.',len(reps)*128,'extensions.',nvalid,'admissible. Largest sum',worst,flush=True)
    print('SHA256 of signed sums',digest.hexdigest(),flush=True)
    return nvalid,worst,digest.hexdigest()

if __name__=='__main__':
    paths=sys.argv[1:] or sorted(here.glob('graph*.json'))
    if not paths:
        raise SystemExit('Missing certificates')
    certs=[read(file) for file in paths]
    for c in certs:
        check_eight(c)
    check_local(certs)
    print('PASS. All integer inequalities verified.')

