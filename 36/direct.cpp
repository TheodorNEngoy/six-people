/*
  Alternate global check. No canonical seven-root relabellings are used.
  Generate graphs by induction, comparing every adjacency bit after sorting
  by vertex signatures. For the eight-prefix score sum every ordering. For
  five- and seven-root terms visit ordered roots directly, pruning only prefixes that
  cannot match any term. The two orders of the nonroots are summed together.
*/
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <cassert>
#include <cstdint>
#ifdef NDEBUG
#error Assertions are required
#endif
using namespace std;
using Code=uint64_t;
using Z=__int128;
constexpr int bits(int n){return n*(n-1)/2;}
constexpr Code first(int n){return (Code(1)<<bits(n))-1;}
int pc(int x){return __builtin_popcount(unsigned(x));}
void printnum(Z n){
    if(n<0){cout.put('-');n=-n;}
    if(n>9)printnum(n/10);
    cout.put('0'+int(n%10));
}
int choose(int n,int k){
    int ret=1;
    for(int i=1;i<=k;i++)ret=ret*(n+1-i)/i;
    return ret;
}
struct Graph {
    int e[9]={};
    int n;
    Graph(Code mask,int size):n(size){
        for(int i=1;i<n;i++)for(int j=0;j<i;j++)if((mask>>(bits(i)+j))&1){
            e[i]|=1<<j; e[j]|=1<<i;
        }
    }
    bool bad()const{
        // Earlier vertices were checked at the preceding step.
        for(int s=1<<(n-1);s<1<<n;s++)if(pc(s)==6){
            int d=pc(e[n-1]&s);
            bool same=true;
            for(int w=s;w;w&=w-1)if(pc(e[__builtin_ctz(w)]&s)!=d){same=false;break;}
            if(same)return true;
        }
        return false;
    }
    int link(int v,const int* order,int count)const{
        int result=0;
        for(int i=0;i<count;i++)result|=((e[v]>>order[i])&1)<<i;
        return result;
    }
    Code canon(int s,bool invert)const{
        // A signature is only used to order the cells. Try every order
        // inside each equal-signature cell and retain the least full mask.
        int a[9],d[9]={},size=pc(s);
        uint64_t key[9]={};
        int at=0;
        for(int w=s;w;w&=w-1){
            int i=__builtin_ctz(w);
            d[i]=pc(e[i]&s);if(invert)d[i]=size-1-d[i];
            a[at++]=i;
        }
        for(int i=0;i<size;i++){
            int v=a[i],friends=s&(invert?~(e[v]|(1<<v)):e[v]);
            int tri=0;
            key[v]=Code(d[v])<<48;
            for(int w=friends;w;w&=w-1){
                int u=__builtin_ctz(w);
                key[v]+=Code(1)<<(d[u]*4);
                int nb=invert?~(e[u]|(1<<u)):e[u];
                tri+=pc(nb&friends);
            }
            key[v]+=Code(tri)<<40;
        }
        for(int i=1;i<size;i++){
            int j=i;
            while(j>0&&key[a[j-1]]>key[a[j]]){swap(a[j-1],a[j]);j--;}
        }
        int lo[9],hi[9],nc=0;
        for(int i=0;i<size;){
            int j=i+1;
            while(j<size&&key[a[i]]==key[a[j]])j++;
            if(j>i+1){lo[nc]=i;hi[nc]=j;nc++;}
            i=j;
        }
        Code best=first(size);
        int c;
        do{
            Code mask=0;
            for(int i=1;i<size;i++)mask|=Code(link(a[i],a,i))<<bits(i);
            best=min(best,mask^(invert?first(size):0));
            c=0;
            while(c<nc&&!next_permutation(a+lo[c],a+hi[c]))c++;
        }while(c<nc);
        return best;
    }
    Code name(int s)const{
        int edges=0;
        for(int w=s;w;w&=w-1)edges+=pc(e[__builtin_ctz(w)]&s);
        if(edges==bits(pc(s)))return min(canon(s,false),canon(s,true));
        return canon(s,edges>bits(pc(s)));
    }
};
constexpr int order_n=36;
constexpr int r[8]={0,0,1,2,3,4,7,5},k[8]={3,4,3,3,2,2,1,2};
constexpr int dim[8]={4,11,20,120,72,272,128,1056},sizeflag[6]={8,64,64,1024,128,512};
static int flags[6][1024],localid[7][32768];
static long long localcoef[4][135];
static int id[6][64],root5[1024],pair5[2048],root7[1<<21],prefix[7][32768];
static vector<vector<Z>> table(1);
static Z pre[1<<21];
static bool impossible[1<<21];
int nextint(){
    int x;cin>>x;assert(cin);return x;
}
void read_all(){
    for(int f=0;f<6;f++)for(int m=0;m<sizeflag[f];m++){
        int x=flags[f][m]=nextint();
        assert(x<dim[f]&&(x>=0||(f==3&&(m&1))));
    }
    for(int& z:pair5){z=nextint();assert(z>=0&&z<1056);}
    for(int i=0;i<=6;i++)for(int z=0;z<1<<bits(i);z++)
        localid[i][z]=nextint();
    for(int t:{2,3})for(int i=0;i<(t==2?135:45);i++)cin>>localcoef[t][i];
    int count=nextint();
    for(int block=0;block<count;block++){
        int f=nextint(),root=nextint();
        assert(0<=f&&f<8&&root>=0&&Code(root)<=first(r[f]));
        long long w;cin>>w;assert(w>0);
        int d=dim[f];
        int& row=f==6?root7[root]:(f==7?root5[root]:id[f][root]);
        if(!row){row=int(table.size());table.emplace_back(d*d,0);}
        if(f>=6)for(int j=1;j<r[f];j++)prefix[j][root&first(j)]=1;
        long long q[1056];for(int i=0;i<d;i++)cin>>q[i];
        assert(cin);
        for(int i=0;i<d;i++)if(q[i]){
            Z weight=Z(w)*q[i];
            for(int j=0;j<d;j++)table[row][i*d+j]+=weight*q[j];
        }
    }
    string junk;assert(!(cin>>junk));
}
inline int extra(unsigned g,int t,int b,int a){
    // Encode the b consecutive vertices starting at a and their links
    // to t roots. The rooted three-vertex table retains a zero root bit.
    int v=0,p=t==2;
    for(int j=0;j<b;j++){
        unsigned row=g>>bits(a+j);
        v|=(row&((1u<<t)-1))<<p; p+=t;
        v|=((row>>a)&((1u<<j)-1))<<p; p+=j;
    }
    return v;
}
inline int flag(unsigned g,int f,int start){return flags[f][extra(g,r[f],k[f],start)];}
int all_links[4][7];
inline bool local(unsigned g,int t,int j,Z& val){
    if((g&first(t))||(g&all_links[t][j])!=unsigned(all_links[t][j]))return true;
    int code=0;
    for(int a=1;a<j;a++)code|=((g>>(bits(t+a)+t))&((1u<<a)-1))<<bits(a);
    int key=localid[j][code];
    if(key<0)return false;
    assert(key<(t==2?135:45));
    val+=Z(localcoef[t][key])*choose(order_n-t,j);
    return true;
}
int low[6][16384],high[6][16384];
void prepare(){
    for(int t:{2,3})for(int j=1;j<=8-t;j++)
        all_links[t][j]=all_links[t][j-1]|(((1<<t)-1)<<bits(t+j-1));
    for(unsigned m=0;m<=first(7);m++){
        Z sum=0;
        for(int i=0;i<6;i++){
            int h=id[i][m&first(r[i])];if(!h)continue;
            int a=flag(m,i,r[i]);assert(a>=0);
            for(int j=0;j<=k[i];j++){
                if(r[i]+2*k[i]-j>7)continue;
                int b=flag(m,i,r[i]+k[i]-j);assert(b>=0);
                sum+=table[h][a*dim[i]+b]*choose(k[i],j)*choose(order_n-r[i]-k[i],k[i]-j);
            }
        }
        for(int t:{2,3})for(int j=0;j<=7-t;j++)
            if(!local(m,t,j,sum))impossible[m]=true;
        pre[m]=sum;
    }
    for(int i:{1,3,5}){
        for(Code g=0;g<=first(r[i]);g++)if(id[i][g]){
            for(auto& s:table[id[i][g]])s*=choose(order_n-r[i]-k[i],k[i]);
        }
        for(unsigned m=0;m<16384;m++){
            low[i][m]=extra(m,r[i],k[i],8-k[i]);
            high[i][m]=extra(m<<14,r[i],k[i],8-k[i]);
        }
    }
}
inline Z score8(unsigned g){
    assert(!impossible[g&first(7)]);
    Z sum=pre[g&first(7)];
    for(int i:{1,3,5}){
        int h=id[i][g&first(r[i])];
        if(!h)continue;
        int a=flag(g,i,r[i]),b=flags[i][low[i][g&16383]|high[i][g>>14]];
        assert(a>=0&&b>=0);
        sum+=table[h][a*dim[i]+b];
    }
    for(int t:{2,3}){
        bool ok=local(g,t,8-t,sum);
        assert(ok);
    }
    return sum;
}
Z ordered8(const Graph& g,int* a,int used,int free,unsigned m){
    if(!free)return score8(m)+score8(m^first(8));
    Z sum=0;
    for(int w=free;w;w&=w-1){
        int i=__builtin_ctz(w);
        a[used]=i;
        sum+=ordered8(g,a,used+1,free^(1<<i),m|(g.link(i,a,used)<<bits(used)));
    }
    return sum;
}
// Four positions remain when the five roots match. Visit all their orders
// and evaluate the three terms in formula (1) without a multiplicity table.
Z five_root_score(const Graph& g,int* a,int free,unsigned m){
    Z sum=0;
    for(int flip : {0,1}){
        int h=root5[m^(flip*first(5))];if(!h)continue;
        const auto& M=table[h];
        int x[4],link[4],label[4][4],ct=0;
        for(int w=free;w;w&=w-1){
            int i=__builtin_ctz(w);
            x[ct]=i;
            link[ct++]=g.link(i,a,5)^(31*flip);
        }
        assert(ct==4);
        for(int u=0;u<4;u++)for(int v=0;v<u;v++){
            int e=((g.e[x[u]]>>x[v])&1)^flip;
            label[u][v]=label[v][u]=pair5[link[u]+32*link[v]+1024*e];
        }
        constexpr int sides=1056;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j)
        for(int k=0;k<4;k++)if(i!=k&&j!=k){
            int l=6-i-j-k;
            int A=label[i][j];
            sum+=choose(order_n-7,2)*M[A*sides+label[k][l]]
                +2*(order_n-7)*M[A*sides+label[j][k]]+M[A*sides+A];
        }
    }
    return sum;
}

Z ordered7(const Graph& g,int* a,int used,int free,unsigned m){
    if(used==7){
        int i=__builtin_ctz(free),j=__builtin_ctz(free^(1<<i));
        Z sum=0;
        for(int flip:{0,1}){
            int h=root7[m^(flip*first(7))];if(!h)continue;
            int x=g.link(i,a,7)^(127*flip),y=g.link(j,a,7)^(127*flip);
            auto& M=table[h];
            sum+=M[x*128+x]+M[y*128+y]+2*(order_n-8)*M[x*128+y];
        }
        return sum;
    }
    Z sum=used==5 ? five_root_score(g,a,free,m) : 0;
    if(used&&!prefix[used][m]&&!prefix[used][m^first(used)])return sum;
    for(int w=free;w;w&=w-1){
        int i=__builtin_ctz(w);
        a[used]=i;
        sum+=ordered7(g,a,used+1,free^(1<<i),m|(g.link(i,a,used)<<bits(used)));
    }
    return sum;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);read_all();prepare();
    map<Code,Z> layer{{0,0}},prior;
    for(int n=2;n<=9;n++){
        layer.swap(prior);
        layer.clear();
        for(auto [m,v]:prior)for(int x=0;x<1<<(n-1);x++){
            Graph g(m|(Code(x)<<bits(n-1)),n);
            if(!g.bad())layer.emplace(g.name((1<<n)-1),0);
        }
        cerr<<"Order "<<n<<" representatives "<<layer.size()<<'\n';
        if(n==8){
            assert(layer.size()==5240);
            for(auto& [m,value]:layer){
                Graph g(m,8);int a[8];
                value=ordered8(g,a,0,255,0);
            }
        }
        if(n==9){
            assert(layer.size()==95902);
            int count=0;
            for(auto& [m,value]:layer){
                Graph g(m,9);int a[9];
                for(int i=0;i<9;i++)value+=prior.at(g.name(511^(1<<i)));
                value+=ordered7(g,a,0,511,0);
                if(value>=0){cerr<<"Nonnegative score at mask "<<m<<'\n';return 1;}
                printnum(value);cout.put('\n');
                if(++count%10000==0)cerr<<count<<" scores checked\n";
            }
        }
    }
}
