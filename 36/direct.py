"""Alternate global checker. Read the certificate alone. Generate separate index
tables, and call the C++ program to sum the ordered samples.
Run check.py as well to check the local inequalities.
"""
from itertools import combinations, combinations_with_replacement, permutations
from math import comb
from pathlib import Path
from subprocess import run
import json
import sys

if not __debug__:
    raise SystemExit('Run without -O')
here=Path(__file__).resolve().parent
c=json.loads((here/'graph36.json').read_text())
assert c['order']==36 and c['window']==9
def bitcount(n):
    return n*(n-1)//2
def graphs(n):
    for code in range(1<<bitcount(n)):
        adj=[set() for _ in range(n)]
        for a in range(1,n):
            for b in range(a):
                if code & (1<<(bitcount(a)+b)):
                    adj[a].add(b)
                    adj[b].add(a)
        yield code,adj

def canonical(n,r=0,local=False):
    """Rank admissible masks by their least integer image fixing the roots."""
    names=[-1]*(1<<bitcount(n))
    seen=set()
    kinds=0
    for code,g in graphs(n):
        if code in seen or (r==2 and code&1):
            continue
        allowed=True
        if local:
            for k,d in ((4,2),(5,4),(6,None)):
                for T in combinations(range(n),k):
                    degrees={len(g[i].intersection(T)) for i in T}
                    if (d is None and len(degrees)==1) or degrees=={d}:
                        allowed=False
                        break
        for perm in permutations(range(r,n)):
            order=tuple(range(r))+perm
            image=0
            for b,a in combinations(range(n),2):
                image|=(order[a] in g[order[b]])<<(bitcount(a)+b)
            assert image>=code
            seen.add(image)
            if allowed:
                names[image]=kinds
        if allowed:
            kinds+=1
    return names,kinds

# Flag indices for blocks with r roots, k extra vertices.
flags={}
for r,k in ((0,4),(2,3)):
    flags[r],count=canonical(r+k,r)
    assert count=={0:11,2:120}[r]
sig=[]
for _,g in graphs(4):
    v=[len(g[j]-{0}) for j in range(1,4)]
    sig.append((sum(v)//2,len(g[0]),sum(v[j-1] for j in g[0])))
keys=sorted(set(sig))
assert len(keys)==20
flags[1]=[keys.index(x) for x in sig]
flags[0,3]=[x.bit_count() for x in range(8)]
for r in (3,4,5):
    count=1<<r
    pairs=list(combinations_with_replacement(range(count),2))
    flags[r]=[2*pairs.index(tuple(sorted((z%count,(z//count)%count))))+(z//(count*count))
              for z in range(2*count*count)]

# Independent local shape tables. Skip masks forbidden by the local hypotheses.
four=['0000','0011','0112','0222','1113','1111','1122','1223','2233','3333']
loc=[[0],[1],[2,3],[4+x.bit_count() for x in range(8)],[]]
for _,g in graphs(4):
    h=''.join(map(str,sorted(map(len,g))))
    loc[4].append(-1 if h=='2222' else 8+four.index(h))
for n,shift,required in ((5,18,27),(6,45,90)):
    names,count=canonical(n,local=True)
    assert count==required
    loc.append([a+shift if a>=0 else -1 for a in names])

lines=[]
def send(v):
    lines.append(' '.join(map(str,v)))
# Each line is one lookup table. The C++ side computes the extra-vertex code.
for r in ((0,3),0,1,2,3,4,5):
    send(flags[r])
for row in loc:send(row)
limit=0
for t,size in ((2,135),(3,45)):
    w=c['pools'][str(t)]
    assert len(w)==size and all(type(a)==int and abs(a)<2**63 for a in w)
    limit+=sum(abs(a) for a in w)*comb(36-t,8-t)
    send(w)
formats={(0,3):('edges',4),(0,4):('shape4',11),(1,3):('triple',20),
         (2,3):('rooted3',120),(3,2):('pair',72),(4,2):('pair',272),(7,1):('links',128),(5,2):('pair',1056)}
order=list(formats)
send([len(c['terms'])])
for w,kind,r,m,k,flag,q in c['terms']:
    assert kind=='square' and type(w)==int and 0<w<2**63
    assert all(type(a)==int for a in (r,m,k))
    assert formats[r,k]==(flag,len(q)) and 0<=m<1<<bitcount(r)
    assert r>=3 or m==0
    assert all(type(a)==int and abs(a)<2**62 for a in q)
    limit+=w*max(map(abs,q))**2*comb(36-r,k)
    send([order.index((r,k)),m,w]+q)
assert 725760*limit < 2**125
print('Absolute sum bound in bits',(725760*limit).bit_length(),flush=True)
p=run([str(here/'direct')],input=('\n'.join(lines)+'\n').encode('ascii'),check=True,stdout=-1)
values=sorted(map(int,p.stdout.splitlines()))
assert len(values)==95902 and values[-1]<0
print('Signed range',values[0],values[-1])
from hashlib import sha256
print('SHA256 of sorted sums',sha256(''.join(str(v)+'\n' for v in values).encode()).hexdigest())
print('PASS. Direct global replay complete.')
