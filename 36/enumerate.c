/* Exhaustively generate local graphs up to order 16.
   Requires a C11 compiler with __builtin_popcount and __builtin_ctz.
   No external libraries or input files. To compile and run:
   cc -O3 -std=c11 enumerate.c -o enumerate && ./enumerate
   The flag --stream sends one induced-subgraph count vector per line to the Python verifier.
   Counts and progress always go to stderr.

   Inductive coverage is independent of how good our labelling heuristic is.
   Every discarded duplicate had precisely the same adjacency bits after a
   permutation, with both 64-bit halves compared (never just a hash).
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <inttypes.h>
#define MAX 16
#define ONE(i) (1u<<(i))
#define MASK(m) (ONE(m)-1)
typedef unsigned U;
typedef struct {uint64_t a,b;} Code;
typedef struct {U adj[MAX];} Graph;
typedef struct {uint64_t label;int v,group;} Cell;
typedef struct {int count;size_t size;Code *slot;Graph *list;} Set;
static int stream=0;
static inline int pc(U z){return __builtin_popcount(z);}
static inline int take(U *z){int i=__builtin_ctz(*z);*z&=*z-1;return i;}
static int lt(Code x,Code y){return x.a!=y.a?x.a<y.a:x.b<y.b;}
static int cell_le(Cell x,Cell y){
 return x.group!=y.group?x.group<y.group:x.label<=y.label;
}
/* Sort vertices by successive neighbourhood colour profiles. Individualize
   ties except for classes of interchangeable twins. Encode the permuted graph. */
static Code canonical(const Graph *G,int n,const int *prior){
 int colors[MAX],nv=0;Cell t[MAX];U sets[MAX];
 for(int i=0;i<n;i++){colors[i]=prior[i];if(colors[i]>=nv)nv=colors[i]+1;}
 for(;;){
  for(int i=0;i<n;i++){
    uint64_t parts=0;
    for(U A=G->adj[i];A;){int j=take(&A);parts+=UINT64_C(1)<<(4*colors[j]);}
    Cell x={parts,i,colors[i]};int j=i;
    while(j&&!cell_le(t[j-1],x)){t[j]=t[j-1];j--;}
    t[j]=x;
  }
  int k=-1;
  for(int i=0;i<n;i++){
    if(!i||t[i].label!=t[i-1].label||t[i].group!=t[i-1].group)sets[++k]=0;
    sets[k]|=ONE(t[i].v);colors[t[i].v]=k;
  }
  if(k+1==nv){nv=k+1;break;}
  nv=k+1;
 }
 for(int c=0;c<nv;c++){
    U S=sets[c];int v=take(&S);
    int split=0;
    for(U z=S;z;){int i=take(&z);
     if((G->adj[v]^G->adj[i])&~(ONE(i)|ONE(v))){split=1;break;}
    }
    if(!split)continue;
    Code best={UINT64_MAX,UINT64_MAX};
    for(U z=sets[c];z;){
      int i=take(&z);colors[i]=nv;
      Code test=canonical(G,n,colors);colors[i]=c;
      if(lt(test,best))best=test;
    }
    return best;
 }
 Code key={1,0};
 for(int i=1;i<n;i++)for(int j=0;j<i;j++){
   key.a=(key.a<<1)|(key.b>>63);
   key.b=(key.b<<1)|((G->adj[t[i].v]>>t[j].v)&1u);
 }
 /* The marker can also serve as the occupied bit. */
 key.a|=(UINT64_C(1)<<63);
 return key;
}
static void allocate(Set *s,size_t cap){
 s->size=cap; s->count=0;
 s->slot=calloc(cap,sizeof(Code)); s->list=malloc((cap/2)*sizeof(Graph));
 if(!s->slot||!s->list){perror("memory");exit(1);}
}
static size_t place(const Set*s,Code key){
 uint64_t mix=key.b+key.a*UINT64_C(0x9e3779b97f4a7c15);
 mix=(mix^(mix>>30))*UINT64_C(0xbf58476d1ce4e5b9);
 mix=(mix^(mix>>27))*UINT64_C(0x94d049bb133111eb);
 size_t i=(mix^(mix>>31))&(s->size-1);
 while(s->slot[i].a&&(s->slot[i].a!=key.a||s->slot[i].b!=key.b))i=(i+1)&(s->size-1);
 return i;
}
static void add(Set*s,const Graph*g,int n){
 static const int zero[MAX]={0};
 Code key=canonical(g,n,zero);
 size_t i=place(s,key);
 if(s->slot[i].a)return;
 if(2*(size_t)s->count>=s->size){
   Set w; allocate(&w,s->size*2);
   for(size_t k=0;k<s->size;k++)if(s->slot[k].a){
     size_t h=place(&w,s->slot[k]);w.slot[h]=s->slot[k];
   }
   memcpy(w.list,s->list,s->count*sizeof(Graph));w.count=s->count;
   free(s->slot);free(s->list);*s=w;i=place(s,key);
 }
 s->slot[i]=key;s->list[s->count++]=*g;
}
/* If S with t old vertices becomes d-regular upon adding one vertex,
   2 e(S)=(t-1)d. Every old degree is d or d-1, and the new vertex
   must be joined precisely to the vertices of degree d-1 in S. */
typedef struct {uint16_t S,adj;} Ban;
static int rules(const Graph*g,int n,Ban *ban){
 int b=0;
 for(int t=3;t<=5;t++){
   for(U S=MASK(t);S<ONE(n);){
    int sum=0,lo=t,hi=-1;U small=0;
    for(U A=S;A;){
      int i=take(&A),k=pc(S&g->adj[i]);
      sum+=k;
      if(k>hi)hi=k;
      if(k<lo){lo=k;small=0;}
      if(k==lo)small|=ONE(i);
    }
    int d=sum/(t-1);
    if(d*(t-1)==sum&&d>=hi&&lo+1>=d
       &&(t!=3||d==2)&&(t!=4||d==4)){
      U attach=lo==d?0:small;
      if(pc(attach)!=d)abort();
      if(b>=5000)abort();
      ban[b++]=(Ban){(uint16_t)S,(uint16_t)attach};
    }
    U low=S&(-S),next=S+low;
    S=next|(((next^S)>>2)/low);
   }
 }
 return b;
}
static void extend(const Graph*g,int n,Set*children){
 Ban ban[5000];int b=rules(g,n,ban);
 int delta=n,deg[MAX];U mins=0;
 for(int i=0;i<n;i++){
    int d=deg[i]=pc(g->adj[i]);
    if(d<delta){delta=d;mins=0;}
    if(d==delta)mins|=ONE(i);
 }
 /* In any child, choose to add last a minimum-degree vertex whose sum
    of neighbour degrees is least among minimum-degree vertices. */
 for(U A=0;A<ONE(n);A++){
    int d=pc(A);
    if(d>delta+1||(d>delta&&(mins&~A)))continue;
    int z=0;while(z<b&&(A&ban[z].S)!=ban[z].adj)z++;
    if(z<b)continue;
    if(d>=delta){
      int cost=d;for(U x=A;x;){int i=take(&x);cost+=deg[i];}
      int drop=0;
      for(int i=0;i<n;i++)if(deg[i]+(int)((A>>i)&1)==d){
        int t=pc(A&g->adj[i])+d*((A>>i)&1u);
        for(U x=g->adj[i];x;){int j=take(&x);t+=deg[j];}
        if(t<cost){drop=1;break;}
      }
      if(drop)continue;
    }
    Graph child=*g;child.adj[n]=A;
    for(U x=A;x;){int i=take(&x);child.adj[i]|=ONE(n);}
    add(children,&child,n+1);
 }
}
#include "profiles.h"
int main(int argc,char**argv){
 if(argc>1&&!strcmp(argv[1],"--stream"))stream=1;
 _Static_assert(MAX==16 && sizeof(U)>=4,"indices require 32-bit unsigned arithmetic");
 Set parents;allocate(&parents,8);
 parents.count=1;parents.list[0]=(Graph){{0}};
 for(int n=0;n<=MAX;n++){
   fprintf(stderr,"%2d %9d\n",n,parents.count);fflush(stderr);
   if(n==MAX){if(parents.count)exit(2);break;}
   Set next;allocate(&next,32);
   for(int k=0;k<parents.count;k++){
     Graph *g=&parents.list[k];
     if(stream)show(g,n);
     extend(g,n,&next);
   }
   free(parents.list);free(parents.slot);parents=next;
 }
 free(parents.list);free(parents.slot);
 if(fflush(stdout)||ferror(stdout))return 2;
 return 0;
}

