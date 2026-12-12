"""Optional, independent identification of the 16 published 27-vertex examples.
Pass the original regsub_eq6.27some.g6 from Brendan McKay's data page.
Python 3.10+ standard library. The public data are not needed for count.c.
"""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

def graph6(s):
    n=s[0]-63
    assert n==27 and len(s)==60 and all(63<=x<=126 for x in s)
    adj=[set() for i in range(n)]
    k=0
    for i in range(n):
        for j in range(i):
            if (s[1+k//6]-63) & (32>>(k%6)):
                adj[i].add(j)
                adj[j].add(i)
            k+=1
    return adj

def identify(g):
    V=set(range(len(g)))
    (x,)=[i for i in V if len(g[i])<=3]
    (y,)=[i for i in V if len(g[i])>=23]
    H=V-{x,y}
    assert len(H)==25 and all(len(g[i]&H)==12 for i in H)
    block={}
    for i in H:
        group={j for j in H if len(((g[i]^g[j])&H)-{i,j})<=2}
        block[i]=frozenset(group)
    groups=set(block.values())
    assert len(groups)==5 and all(len(A)==5 for A in groups)
    assert set().union(*groups)==H
    for A in groups:
        assert all(len(g[i]&A)==2 for i in A)
        assert sum(B<=g[min(A)] for B in groups if B!=A)==2
        for B in groups-{A}:
            assert sum(len(g[i]&B) for i in A) in (0,25)
    P=g[x]&H
    Q=H-g[y]
    for S,edge in [(P,False),(Q,True)]:
        if not S:continue
        a,b=sorted(S)
        assert block[a]==block[b] and (a in g[b])==edge
    if not Q:case=int(bool(P))
    elif not P:case=2
    elif block[min(P)]!=block[min(Q)]:case=6 if min(P) in g[min(Q)] else 7
    elif not P&Q:case=5
    else:
        (a,)=P-Q
        (b,)=Q-P
        case=3 if a in g[b] else 4
    return str(case)+str(int(x in g[y]))

if __name__=='__main__':
    if not __debug__:raise SystemExit("Run without -O")
    data=Path(sys.argv[1]).read_bytes()
    print("Data SHA256",sha256(data).hexdigest())
    rows=data.splitlines()
    assert len(rows)==8
    seen=Counter()
    for j,s in enumerate(rows,1):
        G=graph6(s)
        C=[set(range(27))-{i}-G[i] for i in range(27)]
        a,b=identify(G),identify(C)
        print("Line",j,"case",a,"complement",b)
        seen.update([a,b])
    assert seen==Counter(str(i)+str(j) for i in range(8) for j in range(2))
    print("PASS. Every listed case occurs exactly once.")

