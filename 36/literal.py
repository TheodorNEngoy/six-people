"""Check one nine-vertex graph by summing all 725,760 outcomes directly.
With no arguments test the largest-sum graph. An optional first argument is another
36-bit mask and the second is the signed sum to test, both written in decimal.
"""
from itertools import permutations,combinations
from functools import lru_cache
from collections import defaultdict
from math import comb
from pathlib import Path
import json,sys
if not __debug__:raise SystemExit("Use ordinary Python without -O.")
data=json.loads(Path(__file__).with_name("graph36.json").read_text())
assert len(sys.argv) in (1,3)
m=int(sys.argv[1]) if len(sys.argv)>1 else 67092086791
assert 0 <= m < (1<<36)
n=data['order']
expected=int(sys.argv[2]) if len(sys.argv)>1 else -385572756813621449280
assert n==36 and data["window"]==9
def acq(i,j):
    if i==j:return 0
    i,j=sorted([i,j])
    return m//(2**(comb(j,2)+i))%2
fo=('0000','0011','0112','0222','1113','1111','1122','1223','2233','3333')
fi=(0,1,3,7,11,12,13,15,31,63,75,76,77,79,86,87,95,116,117,119,127,223,235,236,239,255,511)
@lru_cache(None)
def rootsign(k):
    h=8-2*k
    ids={}
    for code in range(0,1<<comb(k+h,2),1<<comb(h,2)):
        if code in ids:continue
        label=len(set(ids.values()))
        for order in permutations(range(h,h+k)):
            seq=tuple(range(h))+order
            new=0
            for i,j in combinations(range(h+k),2):
                a,b=sorted([seq[i],seq[j]])
                new|=((code>>(comb(b,2)+a))&1)<<(comb(j,2)+i)
            ids[new]=label
    return ids
si=[1, 3, 7, 11, 12, 13, 15, 31, 63, 75, 76, 77, 79, 86, 87, 95, 116, 117, 119, 127, 223, 235, 236, 239, 255, 511, 1099, 1100, 1101, 1103, 1108, 1109, 1110, 1111, 1119, 1140, 1141, 1143, 1151, 1183, 1185, 1187, 1191, 1194, 1195, 1196, 1198, 1199, 1214, 1215, 1247, 1259, 1260, 1263, 1268, 1269, 1271, 1279, 1460, 1461, 1463, 1468, 1469, 1471, 1535, 1972, 1973, 1975, 1983, 3295, 3307, 3311, 3327, 3441, 3447, 3451, 3455, 3583, 3875, 3879, 3887, 3903, 3947, 3948, 3951, 3967, 7679, 7903, 7915, 7935]
limit=len(data['pools']['2'])==135
triples=set()
for x in range(8):
    for y in range(8):
        c=[(x>>i)%2 for i in range(3)]
        e=[(y>>i)%2 for i in range(3)]
        triples.add((sum(e),sum(c),sum(c[i]*(e[i]+e[i-1]) for i in range(3))))
tri=sorted(triples)
assert len(tri)==20
by=defaultdict(list)
for w,kind,r,t,k,fmt,q in data['terms']:
    assert kind=='square' and w>0
    by[r,t,k,fmt].append((w,q))
kinds=sorted(set((r,k,fmt) for r,t,k,fmt in by))
@lru_cache(None)
def product(r,t,k,fmt,a,b):
    return sum(w*q[a]*q[b] for w,q in by[r,t,k,fmt])
def simulate(flip):
    E=[[int(i!=j and (acq(i,j)^flip)) for j in range(9)] for i in range(9)]
    @lru_cache(None)
    def mask(P):
        return sum(E[P[j]][P[i]]*2**(comb(j,2)+i) for j in range(1,len(P)) for i in range(j))
    @lru_cache(None)
    def local(V):
        if len(V)<=1:return len(V)
        if len(V)<=3:return (2 if len(V)==2 else 4)+sum(E[i][j] for i,j in combinations(V,2))
        if len(V)==4:return 8+fo.index(''.join(str(a) for a in sorted(sum(E[i][j] for j in V) for i in V)))
        if len(V)==6:return 45+si.index(min(map(mask,permutations(V))))
        assert len(V)==5
        return 18+fi.index(min(map(mask,permutations(V))))
    @lru_cache(None)
    def label(R,T):
        if len(T)==4 or len(T)==3 and len(R)==2:return rootsign(len(T))[mask(R+T)]
        if len(T)==3:
            h=sum(E[i][j] for i,j in combinations(T,2))
            if not R:return h
            linked=[i for i in T if E[i][R[0]]]
            return tri.index((h,len(linked),sum(E[i][j] for i in linked for j in T)))
        a=sorted(sum((2**b)*E[i][v] for b,v in enumerate(R)) for i in T)
        if len(a)==1:return a[0]
        h,l=a
        return 2*(sum(2**len(R)-i for i in range(h))+l-h)+E[T[0]][T[1]]
    sums=defaultdict(int);visits=0
    for P in permutations(range(9)):
        visits+=1
        for t in (2,3):
            R=P[:t]
            if mask(R):continue
            q=data['pools'][str(t)]
            for k in range(8-t+limit):
                if k and not all(E[P[t+k-1]][i] for i in R):break
                sums[-t]+=comb(n-t,k)*q[local(tuple(sorted(P[t:t+k])))]
        for r,k,fmt in kinds:
            R=P[:r];q=mask(R)
            if (r,q,k,fmt) not in by:continue
            a=label(R,tuple(sorted(P[r:r+k])))
            for j in range(k+1):
                T=P[r+k-j:r+k]+P[r+k:r+k+k-j]
                b=label(R,tuple(sorted(T)))
                sums[r]+=comb(k,j)*comb(n-r-k,k-j)*product(r,q,k,fmt,a,b)
    assert visits==362880
    print('Orientation',flip,'orders',visits,'sum',sum(sums.values()),flush=True)
    print("Contributions grouped by root count (negative indices denote local terms)",sorted(sums.items()))
    return sum(sums.values())
assert all(len({sum(acq(i,j) for j in V) for i in V})>1 for V in combinations(range(9),6))
total=simulate(0)+simulate(1)
assert total==expected and total<0,(total,expected)
print('PASS. Literal sum over all 725,760 outcomes on graph',m,'for n',n,'was',total)

