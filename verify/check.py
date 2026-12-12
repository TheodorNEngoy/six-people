"""Exact graph certificate verifier. Python 3.10+ and the adjacent C11 enumerator.

The discovery code and saved optimization data are not used.
Bit i*(i-1)//2+j represents edge (i,j) for i>j. Vertex numbers start at 0.
All weighted calculations use Python integers.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product, chain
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

SIX=[1, 3, 7, 11, 12, 13, 15, 31, 63, 75, 76, 77, 79, 86, 87, 95, 116, 117, 119, 127, 223, 235, 236, 239, 255, 511, 1099, 1100, 1101, 1103, 1108, 1109, 1110, 1111, 1119, 1140, 1141, 1143, 1151, 1183, 1185, 1187, 1191, 1194, 1195, 1196, 1198, 1199, 1214, 1215, 1247, 1259, 1260, 1263, 1268, 1269, 1271, 1279, 1460, 1461, 1463, 1468, 1469, 1471, 1535, 1972, 1973, 1975, 1983, 3295, 3307, 3311, 3327, 3441, 3447, 3451, 3455, 3583, 3875, 3879, 3887, 3903, 3947, 3948, 3951, 3967, 7679, 7903, 7915, 7935]

def read(file):
    c=json.loads(Path(file).read_text())
    assert set(c)=={'window','order','pools','terms'} and c['window']==8
    assert type(c['order'])==int and c['order']>=8
    assert set(c['pools'])=={'2','3'}
    for tag,q in c['pools'].items():
        assert len(q)==(135 if tag=='2' else 45) and all(type(v)==int for v in q)
    for w,kind,r,m,k,flag,q in c['terms']:
        assert all(type(a)==int for a in (w,r,m,k))
        assert kind=='square' and w>0 and 0<=r<=6 and 0<=m<1<<comb(r,2)
        assert r+2*k<=7 or (r,k) in ((6,1),(4,2),(2,3),(0,4))
        assert ((flag=='links' and k==1) or (flag=='pair' and k==2) or
                (flag=='rooted3' and (r,m,k)==(2,0,3)) or
                (flag=='shape4' and (r,m,k)==(0,0,4)) or
                (flag=='edges' and (r,k)==(0,3)) or (flag=='triple' and (r,k)==(1,3)))
        assert type(q)==list and all(type(v)==int for v in q)
        assert len(q)=={'links':1<<r, 'pair':2*comb((1<<r)+1,2), 'edges':4, 'triple':20,'rooted3':120,'shape4':11}[flag]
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
            assert len(v)==135 and v[0]==1 and all(i>=0 for i in v)
            n=v[1]
            assert 0<=n<=15
            for k,(a,b) in enumerate(((0,1),(1,2),(2,4),(4,8),(8,18),(18,45),(45,135))):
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
PAIRS={r:{p:i for i,p in enumerate(combinations_with_replacement(range(1<<r),2))} for r in range(5)}

def lookup_five():
    result={}
    for i,m in enumerate(FIVE):
        g=graph(m,5)
        for order in permutations(range(5)):
            label=induced(g,order)
            assert label>=m and result.setdefault(label,i+18)==i+18
    return result
SHAPE=lookup_five()

def lookup_six():
    result={}
    for i,m in enumerate(SIX):
        g=graph(m,6)
        for order in permutations(range(6)):
            label=induced(g,order)
            assert label>=m and result.setdefault(label,i+45)==i+45
    return result
SHAPE6=lookup_six()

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
    four={}
    big={}
    for w,kind,r,m,k,flag,q in c['terms']:
        d=len(q)
        if flag in ('rooted3','shape4'):
            if k not in big:
                big[k]=[[0]*d for i in range(d)]
            M=big[k]
            for i,x in enumerate(q):
                for j,y in enumerate(q):
                    M[i][j]+=w*x*y
            continue
        storage=large if r==6 else four if (r,k)==(4,2) else small[r,k,flag]
        if m not in storage:
            storage[m]=[[0]*d for i in range(d)]
        M=storage[m]
        for i,x in enumerate(q):
            for j,y in enumerate(q):
                M[i][j]+=w*x*y
    return small,large,four,big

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

def make_four_orders(four):
    """Find all orders of a labelled four-set and both coin values taking
    it to each root mask. Both values can occur even for a single mask."""
    lookup=[[] for _ in range(64)]
    for order in permutations(range(4)):
        for flip in (0,1):
            link=[sum((((x>>a)&1)^flip)<<j for j,a in enumerate(order)) for x in range(16)]
            typ=[2*PAIRS[4][tuple(sorted((link[x],link[y])))]+(e^flip)
                 for x in range(16) for y in range(16) for e in (0,1)]
            for r in range(64):
                m=induced(graph(r,4),order)^(63 if flip else 0)
                if m in four:
                    lookup[r].append((four[m],typ))
    return lookup

PARTS=[(R,tuple(i for i in range(8) if i not in R)) for R in combinations(range(8),4)]
def sum_four(g,lookup,n):
    """Total over ordered four-root sets. Number the six possible pairs
    01,02,03,12,13,23. Opposite pairs have indices a,b with a+b=5."""
    c0=8*comb(n-6,2)
    c1=4*(n-6)
    total=0
    for R,A in PARTS:
        maps=lookup[induced(g,R)]
        if not maps:
            continue
        link=[sum(g[i][j]<<a for a,j in enumerate(R)) for i in A]
        types=[32*link[a]+2*link[b]+g[A[a]][A[b]] for a,b in combinations(range(4),2)]
        for M,mapping in maps:
            a,b,c,d,e,f=(mapping[t] for t in types)
            u,v,w,x,y,z=M[a],M[b],M[c],M[d],M[e],M[f]
            disjoint=u[f]+v[e]+w[d]
            meet_one=u[b]+u[c]+u[d]+u[e]+v[c]+v[d]+v[f]+w[e]+w[f]+x[e]+x[f]+y[f]
            coincide=u[a]+v[b]+w[c]+x[d]+y[e]+z[f]
            total+=c0*disjoint+c1*meet_one+4*coincide
    return total

def encoding(g,ids):
    """Cache key. The eight deletion classes speed up the ordering. The
    final key always includes every edge bit of a relabelled graph or
    complement. Any missed symmetry therefore only costs time."""
    degrees=list(map(sum,g))
    def oriented(flip):
        buckets=defaultdict(list)
        for i in range(8):
            buckets[(ids[7-i],7-degrees[i] if flip else degrees[i])].append(i)
        cells=[buckets[key] for key in sorted(buckets)]
        return min(induced(g,order)^(((1<<28)-1) if flip else 0)
                   for parts in product(*(permutations(group) for group in cells))
                   for order in (tuple(chain.from_iterable(parts)),))
    twice_edges=sum(degrees)
    if twice_edges<28:
        return oriented(False)
    if twice_edges>28:
        return oriented(True)
    return min(oriented(False),oriented(True))


def shape_map(r,k):
    """Index the isomorphism type of additional vertices keeping roots fixed.
    Only the empty root graph is used at r=2. Odd masks are excluded there."""
    labels={}
    for m in range(0,1<<comb(r+k,2),1<<comb(r,2)):
        if m in labels:
            continue
        g=graph(m,r+k)
        for P in permutations(range(r,r+k)):
            a=induced(g,tuple(range(r))+P)
            assert a>=m and labels.setdefault(a,m)==m
    order={m:i for i,m in enumerate(sorted(set(labels.values())))}
    return {m:order[h] for m,h in labels.items()}

def bigger(n,blocks):
    """Fix a root order. Sum over unordered pairs of k-sets, using symmetry
    of each matrix and the same overlap counting argument as on seven."""
    plan=[]
    for k,M in blocks.items():
        r=8-2*k
        idx=shape_map(r,k)
        assert len(set(idx.values()))==len(M)
        pos=list(combinations(range(2*k),k))
        pairs=[]
        for i,A in enumerate(pos):
            for j,B in enumerate(pos[:i+1]):
                h=len(set(A)&set(B))
                factor=comb(k,h)*comb(n-r-k,k-h)
                count=factorial(k-h)**2*factorial(h)**2
                pairs.append((i,j,factor*count*(1+(i!=j))))
        orders=[]
        for R in permutations(range(8),r):
            rest=sorted(set(range(8))-set(R))
            orders.append((R,[R+tuple(rest[h] for h in A) for A in pos]))
        plan.append((M,idx,pairs,orders))
    return plan

def sum_bigger(g,plan):
    total=0
    if plan:
        other=[[1-v if i!=j else 0 for j,v in enumerate(row)] for i,row in enumerate(g)]
        for M,idx,pairs,orders in plan:
            for R,lists in orders:
                for graph in (g,other):
                    if R and graph[R[0]][R[1]]:
                        continue
                    flags=[idx[induced(graph,A)] for A in lists]
                    total+=sum(coeff*M[flags[i]][flags[j]] for i,j,coeff in pairs)
    return total

def sum_last_local(g,n,weights):
    """The last local terms require all eight positions.
    Sum over unordered choices of the roots and both orientations."""
    total=0
    for t in (2,3):
        q=weights[str(t)]
        if not any(q[45 if t==2 else 18:]):
            continue
        coeff=factorial(t)*factorial(8-t)*comb(n-t,8-t)
        for R in combinations(range(8),t):
            flip=g[R[0]][R[1]]
            if not all(g[i][j]==flip for i,j in combinations(R,2)):
                continue
            others=tuple(i for i in range(8) if i not in R)
            if not all(g[i][j]!=flip for i in R for j in others):
                continue
            code=induced(g,others)^(((1<<comb(8-t,2))-1) if flip else 0)
            index=SHAPE[code] if t==3 else SHAPE6[code]
            total+=coeff*q[index]
    return total


def check_eight(c):
    """Try every one-vertex extension of each seven-vertex representative.
    Count scores on each eight-vertex graph over exactly 2*8! choices."""
    small,large,four,big=tables(c)
    large_plan=bigger(c["order"],big)
    lookup=make_four_orders(four)
    cache={}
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
            key=encoding(g,ids)
            if key not in cache:
                v=sum_last_local(g,c['order'],c['pools'])
                if four:
                    v+=sum_four(g,lookup,c['order'])
                v+=sum_bigger(g,large_plan)
                cache[key]=v
            value+=cache[key]
            assert value<0,(rep,x,value)
            nvalid+=1
            if worst is None or value>worst:
                worst=value
            digest.update((str(value)+'\n').encode())
    print("Eight-vertex cache.",len(cache),"patterns.",flush=True)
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

