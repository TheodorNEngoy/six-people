/*
 * Check the last step of the nine-vertex certificate.
 * Compile with c++ -std=c++17 -O3 -Wall -Wextra nine.cpp -o nine
 * check.py validates the inputs and bounds the absolute sums.
 * No libraries, lookup tables or files from the search are used.
 */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Do not disable assertions
#endif
using namespace std;
using Z=__int128;
using Mask=uint64_t;
constexpr int N=482, ALL7=(1<<21)-1;
constexpr int off(int j){return j*(j-1)/2;}
inline int edge(Mask g,int i,int j){return int((g>>(off(max(i,j))+min(i,j)))&1);}
Z integer(){
    string s;cin>>s;assert(cin&&!s.empty()&&s.size()<=39);
    bool neg=s[0]=='-'; Z z=0;
    for(size_t i=neg;i<s.size();i++){
        assert(s[i]>='0'&&s[i]<='9');
        z=z*10+s[i]-'0';
    }
    return neg?-z:z;
}
void write(Z v){
    if(v<0){cout.put('-');v=-v;}
    if(v>=10)write(v/10);
    cout.put(char('0'+v%10));
}

struct Move {int r=-1,p=0,flip=0;};
static Move owner[1<<21];
static int rep[N];
static vector<int> fixers[N];
static int linkmap[5040][128];
static bool exists8[N][128];
static Z scores8[N][128], pairs7[N][128][128];

// For each labelled seven-set, describe one relabelling and orientation
// taking it to an input representative. All others are obtained by composing
// with the permutations fixing that representative. An odd number of possible
// edges forbids self-complementarity on seven vertices.
void index7(){
    int p[7]={0,1,2,3,4,5,6};
    int id=0;
    do{
        for(int x=0;x<128;x++)
            for(int j=0;j<7;j++)linkmap[id][x]|=(x>>j&1)<<p[j];
        for(int r=0;r<N;r++){
            int h=0;
            for(int i=1;i<7;i++)for(int j=0;j<i;j++)
                h|=edge(rep[r],p[i],p[j])<<(off(i)+j);
            if(h==rep[r])fixers[r].push_back(id);
            for(int a=0;a<2;a++){
                auto& m=owner[h^(a*ALL7)];
                if(m.r<0)m={r,id,a};
                assert(m.r==r&&m.flip==a);
            }
        }
        id++;
    }while(next_permutation(p,p+7));
    assert(id==5040);
    int count=0;
    for(auto& m:owner)if(m.r>=0)count++;
    assert(count==2026870);
    for(int i=0;i<N;i++)assert(!fixers[i].empty()&&owner[rep[i]].r==i);
}

// Score for one unordered pair of nonroots, summed over both orders.
// Completing a fixed seven-root labelling is possible for exactly one flip.
void kernels(int n,int terms){
    for(int j=0;j<terms;j++){
        int m;long long w,v[128];
        cin>>m>>w;assert(cin&&w>0&&m>=0&&m<=ALL7);
        int r=owner[m].r;assert(r>=0&&m==rep[r]);
        for(auto& x:v)cin>>x;
        assert(cin);
        for(int a=0;a<128;a++)for(int b=0;b<=a;b++)
            pairs7[r][a][b]+=Z(w)*(Z(v[a])*v[a]+Z(v[b])*v[b]+2*Z(n-8)*v[a]*v[b]);
    }
    for(int r=0;r<N;r++){
        Z T[128][128]={};
        for(int p:fixers[r])for(int a=0;a<128;a++)for(int b=0;b<=a;b++){
            int x=linkmap[p][a],y=linkmap[p][b];
            T[a][b]+=pairs7[r][max(x,y)][min(x,y)];
        }
        for(int a=0;a<128;a++)for(int b=0;b<128;b++)
            pairs7[r][a][b]=T[max(a,b)][min(a,b)];
    }
}

// Precompute the effect of deleting one vertex from a graph of order 8 or 9.
// The remaining vertices retain their relative order. Each four chunks of
// nine adjacent bits encode all 36 edges. The link mask records the deleted
// vertex's neighbours in that same order.
struct Part{unsigned reduced=0,links=0;};
static Part tab[10][9][4][512];
void deletion_tables(){
    for(int n=8;n<=9;n++)for(int i=0;i<n;i++){
        int p=0;unsigned bits[36]={},link[36]={};
        for(int a=1;a<n;a++)for(int b=0;b<a;b++,p++){
            if(a==i||b==i){
                int v=a==i?b:a;
                link[p]=1u<<(v-(v>i));
            }else bits[p]=1u<<(off(a-(a>i))+b-(b>i));
        }
        for(int k=0;k<4;k++)for(int h=0;h<512;h++)
            for(int l=0;l<9;l++)if(h>>l&1){
                tab[n][i][k][h].reduced|=bits[9*k+l];
                tab[n][i][k][h].links|=link[9*k+l];
            }
    }
}
inline Part erase_one(int n,int i,Mask g){
    auto& t=tab[n][i];
    Part a=t[0][g&511],b=t[1][(g>>9)&511],c=t[2][(g>>18)&511],d=t[3][(g>>27)&511];
    return {a.reduced|b.reduced|c.reduced|d.reduced,a.links|b.links|c.links|d.links};
}
inline int mapped(const Move& s,int x){return linkmap[s.p][x]^(127*s.flip);}

// Canonical index for an eight-vertex graph. The minimum ranges over
// every choice of last vertex and every way to label the remaining seven
// as their representative. Compare the scores supplied by Python too.
int key8(Mask g,Z& v){
    int best=N*128;
    // Test the entire graph before consulting scores for admissible graphs.
    for(int a=0;a<8;a++)if(owner[erase_one(8,a,g).reduced].r<0)return -1;
    for(int a=0;a<8;a++){
        auto t=erase_one(8,a,g);const auto& w=owner[t.reduced];
        assert(w.r>=0);
        int x=mapped(w,t.links);
        assert(exists8[w.r][x]);
        if(a==0)v=scores8[w.r][x];else assert(v==scores8[w.r][x]);
        for(int p:fixers[w.r])best=min(best,w.r*128+linkmap[p][x]);
    }
    return best;
}

// For five fixed roots a flag consists of an unordered pair of neighbour
// masks together with the edge bit between the two additional vertices.
constexpr int width5=1056;
int label5[32][32][2];
struct Choice5 {int row,flip;array<unsigned char,32> translate;};
vector<Choice5> moves5[1024];
vector<vector<Z>> gram5;
int room_size;
void read5(int n,int terms){
    room_size=n;
    int ix=0;
    for(int a=0;a<32;a++)for(int b=a;b<32;b++)for(int bit=0;bit<2;bit++)
        label5[a][b][bit]=label5[b][a][bit]=ix++;
    assert(ix==width5);
    int ids[1024]={};
    gram5.emplace_back();
    for(int line=0;line<terms;line++){
        int m;long long w,q[width5];cin>>m>>w;
        assert(cin&&m>=0&&m<1024&&w>0);
        for(auto& v:q)cin>>v;
        assert(cin);
        if(!ids[m]){
            ids[m]=int(gram5.size());
            gram5.emplace_back(width5*width5,0);
        }
        auto& B=gram5[ids[m]];
        for(int i=0;i<width5;i++)if(q[i]){
            Z v=Z(q[i])*w;
            for(int j=0;j<=i;j++)B[i*width5+j]+=v*q[j];
        }
    }
    for(auto& B:gram5)if(B.size())for(int i=0;i<width5;i++)for(int j=0;j<i;j++)
        B[j*width5+i]=B[i*width5+j];
    int p[5]={0,1,2,3,4};
    do{
        for(int m=0;m<1024;m++)if(ids[m]){
            int ordinary=0;
            for(int i=1;i<5;i++)for(int j=0;j<i;j++)
                ordinary|=edge(m,p[i],p[j])<<(off(i)+j);
            for(int flip:{0,1}){
                Choice5 choice={ids[m],flip,{}};
                for(int v=0;v<32;v++)for(int i=0;i<5;i++)
                    choice.translate[v]|=(((v>>i)&1)^flip)<<p[i];
                moves5[ordinary^(flip*1023)].push_back(choice);
            }
        }
    }while(next_permutation(p,p+5));
    int ways=0;
    for(auto& v:moves5)ways+=int(v.size());
    assert(ways==240*int(gram5.size()-1));
}
struct FiveSubset {int roots[5],other[4];};
vector<FiveSubset> split5;
void subsets5(){
    for(int s=0;s<512;s++)if(__builtin_popcount(s)==5){
        FiveSubset f;int i=0,j=0;
        for(int v=0;v<9;v++){
            if(s>>v&1)f.roots[i++]=v;else f.other[j++]=v;
        }
        split5.push_back(f);
    }
    assert(split5.size()==126);
}
// The six pairs on the remaining four vertices occur in opposite pairs.
// For fixed A, each disjoint B occurs four times, A itself four times,
// and each B meeting A once occurs just once in its overlap position.
Z sum5(Mask g){
    Z same=0,disjoint=0,single=0;
    for(const auto& sub:split5){
        int m=0,x[4]={},mutual[6]={},h=0;
        for(int i=1;i<5;i++)for(int j=0;j<i;j++)
            m|=edge(g,sub.roots[i],sub.roots[j])<<(off(i)+j);
        for(int i=0;i<4;i++){
            for(int j=0;j<5;j++)x[i]|=edge(g,sub.other[i],sub.roots[j])<<j;
            for(int j=0;j<i;j++)mutual[h++]=edge(g,sub.other[i],sub.other[j]);
        }
        for(const auto& action:moves5[m]){
            const auto& B=gram5[action.row];
            int y[4],t[6],z=0;
            for(int i=0;i<4;i++)y[i]=action.translate[x[i]];
            for(int i=1;i<4;i++)for(int j=0;j<i;j++){
                t[z]=label5[y[i]][y[j]][mutual[z]^action.flip];z++;
            }
            // Pairs listed as 10,20,21,30,31,32. Opposite indices sum to 5.
            for(int i=0;i<6;i++){
                same+=B[t[i]*width5+t[i]];
                for(int j=0;j<i;j++){
                    Z v=B[t[i]*width5+t[j]];
                    if(i+j==5)disjoint+=v;else single+=v;
                }
            }
        }
    }
    return 4*same+4*(room_size-7)*single+4*(room_size-7)*(room_size-8)*disjoint;
}

struct Answer{Z total;int symmetry;};
unordered_map<int,Answer> answers;
static long long valid9=0,labelled9=0;
static int bestkey=-1;
static Mask witness=0;
static Z largest=0;

void test9(Mask g){
    Part sub[9];
    for(int i=0;i<9;i++)sub[i]=erase_one(9,i,g);
    // Each potential regular six lies inside at least one of these seven-sets.
    for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)
        if(owner[erase_one(8,j-1,sub[i].reduced).reduced].r<0)return;
    int key=N*32768,ways=0;
    Z total=0,omit[9]={};
    int seen=0;
    for(int i=0;i<9;i++)for(int j=i+1;j<9;j++){
        auto a=erase_one(8,j-1,sub[i].reduced);
        const auto& w=owner[a.reduced];
        assert(w.r>=0);
        // Colour x is for i, colour y is for j, with the other vertex removed.
        int m=(1<<(j-1))-1;
        int rawx=(sub[i].links&m)|((sub[i].links>>1)&~m);
        int x=mapped(w,rawx),y=mapped(w,a.links),e=edge(g,i,j)^w.flip;
        int r=w.r;
        assert(exists8[r][x]&&exists8[r][y]);
        if(seen>>i&1)assert(omit[i]==scores8[r][y]);
        if(seen>>j&1)assert(omit[j]==scores8[r][x]);
        omit[i]=scores8[r][y];omit[j]=scores8[r][x];
        seen|=(1<<i)|(1<<j);
        total+=pairs7[r][x][y];
        // Count all transformations reaching the least code, including both
        // orders of the pair when their two link masks coincide.
        if((r<<15)>key)continue;
        for(int p:fixers[r]){
            int u=linkmap[p][x],v=linkmap[p][y];
            int k=(r<<15)+(min(u,v)<<8)+(max(u,v)<<1)+e;
            if(k<key){key=k;ways=0;}
            if(k==key)ways+=1+(u==v);
        }
    }
    assert(seen==511&&ways>=1&&725760%ways==0);
    for(auto z:omit)total+=z;
    auto seen_key=answers.find(key);
    if(seen_key!=answers.end()){
        assert(seen_key->second.symmetry==ways);
        valid9++;
        return;
    }
    total+=sum5(g);
    if(total>=0){
        cerr<<"Failure on nine-vertex mask "<<g<<'\n';abort();
    }
    valid9++;
    bool added=answers.emplace(key,Answer{total,ways}).second;
    assert(added);
    if(added){
        labelled9+=725760/ways;
        if(bestkey<0||total>largest){largest=total;bestkey=key;witness=g;}
    }
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int n,nterms,nclasses,nrows,nfive;cin>>n>>nterms>>nclasses>>nrows>>nfive;
    assert(cin&&n==36&&nfive>0&&nclasses==N&&nrows==56926&&nterms>0);
    for(int& v:rep){cin>>v;assert(v>=0&&v<=ALL7);}
    index7();deletion_tables();
    for(int j=0;j<nrows;j++){
        int i,x;cin>>i>>x;
        assert(cin&&i>=0&&i<N&&x>=0&&x<128&&!exists8[i][x]);
        exists8[i][x]=true;scores8[i][x]=integer();
    }
    kernels(n,nterms);read5(n,nfive);subsets5();string junk;assert(!(cin>>junk));
    int ct=0;
    for(int r=0;r<N;r++)for(int x=0;x<128;x++){
        Mask h=rep[r]|(Mask(x)<<21);
        Z v=0;
        int k=key8(h,v);
        assert((k>=0)==exists8[r][x]);
        if(k==r*128+x){
            ct++;
            for(int y=0;y<256;y++)test9(h|(Mask(y)<<28));
        }
    }
    cerr<<"Eight representatives "<<ct<<". Nine candidates "<<ct*256<<". Valid "<<valid9<<".\n";
    cerr<<"Nine classes "<<answers.size()<<". Labelled graphs "<<labelled9<<".\n";
    cerr<<"Largest-sum witness mask "<<witness<<". Canonical key "<<bestkey<<".\n";
    assert(ct==5240&&answers.size()==95902&&labelled9==48687621192LL);
    for(auto& e:answers){write(e.second.total);cout.put('\n');}
}
