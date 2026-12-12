/* An exhaustive, symmetry-free count for the graph of five pentagons.
   Requires C11 and a GCC-compatible population count. No input data.
   cc -std=c11 -O3 -Wall -Wextra count.c -o count && ./count
*/
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define B(i) (1u<<(i))
#define ALL (B(25)-1u)
#define LIMIT 60
typedef unsigned Mask;
typedef struct { Mask vertices, neighbours; } Rule;
typedef struct { Mask links; int count; } Entry;
static Mask g[28];
static Rule tests[27][15000]; /* at most choose(26,4)=14950 per last vertex */
static int size[27];
static Entry *keep;
static size_t used,capacity;
static unsigned long long covered;

static int pc(Mask x){return __builtin_popcount(x);}
static int next_to(int i,int j){return abs(i-j)==1 || abs(i-j)==4;}
static void join(int i,int j){ g[i]|=B(j); g[j]|=B(i); }
static void core(void){
    memset(g,0,sizeof g);
    for(int i=0;i<25;i++)for(int j=0;j<i;j++)
        if(next_to(i/5,j/5) || (i/5==j/5 && next_to(i%5,j%5)))join(i,j);
}
static void add(int i,Mask bits){
    if(bits>=B(i))abort();
    for(int j=0;j<i;j++)if(bits&B(j))join(i,j);
}
/* Direct enumeration of six-subsets. Use it to check the original
   graph, and again to check each extremal witness. */
static int count6(int n,int start,int need,Mask S){
    if(need==0){
        int d=-1;
        for(int i=0;i<n;i++)if(S&B(i)){
            int e=pc(g[i]&S); if(d>=0 && d!=e)return 0;
            d=e;
        }
        return 1;
    }
    int total=0;
    for(int i=start;i<=n-need;i++)total+=count6(n,i+1,need-1,S|B(i));
    return total;
}
/* For each five-set, explicitly TRY ALL 32 possible adjacencies.
   Record every choice which completes it to a regular six-set. */
static void rules(int n,int last_min){
    memset(size,0,sizeof size);
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)
    for(int c=b+1;c<n;c++)for(int d=c+1;d<n;d++)
    for(int e=d+1;e<n;e++){
        if(e<last_min)continue;
        int v[5]={a,b,c,d,e};
        Mask S=B(a)|B(b)|B(c)|B(d)|B(e);
        int deg[5];for(int i=0;i<5;i++)deg[i]=pc(g[v[i]]&S);
        int hits=0;
        for(Mask x=0;x<32;x++){
            int k=pc(x),i=0; Mask T=0;
            for(;i<5;i++){
                int linked=(x>>i)&1;
                if(deg[i]+linked!=k)break;
                if(linked)T|=B(v[i]);
            }
            if(i==5){
                if(++hits>1 || size[e]>=15000)abort();
                tests[e][size[e]++]=(Rule){S,T};
            }
        }
    }
}
static int cost(int i,Mask bits,int start,int bound){
    int s=start;
    for(int j=0;j<size[i];j++){
        Rule r=tests[i][j];
        if((bits&r.vertices)==r.neighbours && ++s>bound)break;
    }
    return s;
}
/* A completed five-set cannot stop contributing when more bits are
   assigned. Every pruned subtree already exceeds our inclusive cap. */
static void generate(int i,Mask bits,int s){
    if(s>LIMIT){covered+=B(25-i);return;}
    if(i==25){
        if(used==capacity){
            capacity=capacity?2*capacity:1024;
            keep=realloc(keep,capacity*sizeof(Entry));if(!keep)abort();
        }
        keep[used++]=(Entry){bits,s};covered++;
        return;
    }
    generate(i+1,bits,cost(i,bits,s,LIMIT));
    generate(i+1,bits|B(i),cost(i,bits|B(i),s,LIMIT));
}
static int cmp(const void *a,const void *b){
    const Entry *p=a,*q=b;
    if(p->count!=q->count)return p->count-q->count;
    return (p->links>q->links)-(p->links<q->links);
}
static void examples(void){
    Mask sparse[8]={0,5,0,5,5,5,5,5};
    Mask absent[8]={0,0,3,3,17,24,3<<5,3<<10};
    for(int j=0;j<8;j++)for(int edge=0;edge<2;edge++){
        core();add(25,sparse[j]);add(26,(ALL^absent[j])|(edge?B(25):0));
        if(count6(27,0,6,0))abort();
        rules(27,25);
        int best=LIMIT,ways=0;Mask witness=0;
        for(size_t k=0;k<used && keep[k].count<=best;k++){
            for(Mask extra=0;extra<4;extra++){
                Mask x=keep[k].links|(extra<<25);
                int s=cost(25,x,keep[k].count,best);
                if(s<=best)s=cost(26,x,s,best);
                if(s<best){best=s;ways=0;}
                if(s==best){if(!ways)witness=x;ways++;}
            }
        }
        if(!ways)abort();
        add(27,witness);
        if(count6(28,0,6,0)!=best)abort();
        printf("Case %d%d  minimum %d  ways %d  witness %u\n",j,edge,best,ways,witness);
        fflush(stdout);
        if(best!=(j?46:60))abort();
    }
}
/* Among three extra vertices, two have <=12 core links after taking
   the complement if necessary. For each such pair, count six-sets
   involving one or both of them, without the third. The double sum
   ranges over UNORDERED pairs of masks with repetition, and BOTH
   possibilities for the edge between the extra vertices. */
static void pairs(void){
    int best=36;Mask u=0,v=0; int link=-1;long long ways=0;
    for(size_t i=0;i<used && 2*keep[i].count<=best;i++){
        Entry p=keep[i];if(pc(p.links)>12)continue;
        core();add(25,p.links);rules(26,25);
        for(size_t j=i;j<used && p.count+keep[j].count<=best;j++){
            Entry q=keep[j];if(pc(q.links)>12)continue;
            for(int e=0;e<=1;e++){
                int t=cost(25,q.links|(e?B(25):0),p.count+q.count,best);
                if(t<best){best=t;ways=0;}
                if(t==best){
                    if(!ways){u=p.links;v=q.links;link=e;}
                    ways++;
                }
            }
        }
    }
    if(!ways)abort();
    core();add(25,u);add(26,v|(link?B(25):0));add(27,B(27)-1);
    if(count6(28,0,6,0)!=best)abort();
    printf("Two sparse vertices  minimum %d  unordered minimizers %lld  witness %u %u %d\n",best,ways,u,v,link);
    if(best!=36)abort();
}
int main(void){
    _Static_assert(sizeof(Mask)>=4,"need 32-bit unsigned");
    core();if(count6(25,0,6,0))abort();
    rules(25,0);generate(0,0,0);
    if(covered!=B(25))abort();
    qsort(keep,used,sizeof(Entry),cmp);
    int zero=0;
    while((size_t)zero<used && !keep[zero].count)zero++;
    printf("Covered %llu core choices. Kept %zu with at most %d groups, including %d with zero.\n",covered,used,LIMIT,zero);
    fflush(stdout);
    if(zero!=52)abort();
    examples();pairs();free(keep);
    puts("PASS. All minima attained and witnesses recounted directly.");
    return 0;
}
