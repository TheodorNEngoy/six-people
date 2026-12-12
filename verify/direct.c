/* Direct global replay. Build with a recent GCC or Clang on a 64-bit machine.
   cc -O3 -std=c11 -Wall -Wextra direct.c -o direct
   python3 -B direct.py

   A 32 MiB bit set covers the entire 2^28 universe. For each unvisited
   graph, try every permutation of the eight vertices and both orientations.
   Mark exactly those images visited. Check the representative for a regular
   six by comparing degrees on all 28 subsets. For an admissible graph,
   literally sum the 80,640 ordered scores, counting repetitions.

   direct.py constructs the flag indices and checks the integer bounds.
   No file from the other verifier is read, apart from the certificate.
*/
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

typedef __int128 Z;
typedef unsigned U;
enum { MASK8=(1u<<28)-1, MASK7=(1u<<21)-1 };
static uint8_t visited[1u<<25],invalid[1u<<21];
static Z prefix[1u<<21],q[4][135];
static int local[7][32768],idx[7][1024],labels[7][32768];
static const int dim[7]={11,20,120,0,272,0,64};
static const int width[7]={4,3,3,0,2,0,1};
static const int roots[5]={0,1,2,4,6};
static int blocks=0;
static Z *gram[150];
static unsigned low[7][16384],high[7][16384],join[4];
static Z largest,total;
static U largest_graph,representative,classes,admissible,scored;
static int ok,edge[8][8],order[8],choices;
static int bits(int n){return n*(n-1)/2;}
static int choose(int n,int k){
    int v=1;
    for(int i=1;i<=k;i++)v=v*(n+1-i)/i;
    return v;
}
static int read_int(void){
    int x;
    if(scanf("%d",&x)!=1)abort();
    return x;
}
static long long read_big(void){
    long long x;
    if(scanf("%lld",&x)!=1)abort();
    return x;
}
static void decimal(Z v){
    if(v<0){putchar('-');v=-v;}
    if(v>=10)decimal(v/10);
    putchar('0'+(int)(v%10));
}
static void prepare(void){
    for(int t=0;t<4;t++){
        int r=roots[t];
        int n=(r==4)?512:1<<bits(r+width[r]);
        for(int j=0;j<n;j++){
            idx[r][j]=read_int();
            if(idx[r][j]>=dim[r]||(idx[r][j]<0&&!(r==2&&(j&1))))abort();
        }
    }
    for(int t=0;t<=6;t++)for(int j=0;j<(1<<bits(t));j++)
        local[t][j]=read_int();
    for(int t=2;t<=3;t++)for(int j=0;j<(t==2?135:45);j++)
        q[t][j]=read_big();
    int terms=read_int();
    for(int i=0;i<terms;i++){
        int r=read_int(),m=read_int();Z weight=read_big();
        if(r<0||r>6||!dim[r]||m<0||m>=1<<bits(r)||weight<=0)abort();
        int d=dim[r];long long vector[272];
        for(int j=0;j<d;j++)vector[j]=read_big();
        if(!labels[r][m]){
            if(++blocks>=150)abort();
            labels[r][m]=blocks;
            gram[blocks]=calloc((size_t)d*d,sizeof(Z));
            if(!gram[blocks])abort();
        }
        Z *matrix=gram[labels[r][m]];
        for(int a=0;a<d;a++)for(int b=0;b<d;b++)
            matrix[a*d+b]+=weight*vector[a]*vector[b];
    }
}
/* Encode k consecutive vertices starting at a, with r ordered roots.
   Omit root-root bits but keep the root bit at position zero for r=2. */
static U extra(U g,int r,int k,int a){
    U mask=0;int p=r==2;
    for(int i=0;i<k;i++){
        for(int j=0;j<r;j++)mask|=((g>>(bits(a+i)+j))&1u)<<p++;
        for(int j=0;j<i;j++)mask|=((g>>(bits(a+i)+a+j))&1u)<<p++;
    }
    return mask;
}
static int flag(U g,int r,int start){
    U word=extra(g,r,width[r],start);
    return r==6?(int)word:idx[r][word];
}
static U sub(U g,int a,int k){return extra(g,0,k,a);}
static int local_score(U g,int t,int k,Z *output){
    int id=local[k][sub(g,t,k)];
    if(id<0||id>=(t==2?135:45))return 0;
    *output+=q[t][id]*choose(39-t,k);
    return 1;
}
/* Terms that do not use position 8 can be tabulated by their 21-bit prefix.
   For r+2k=8 only the disjoint term uses position 8. */
static void build_prefix(void){
    for(int u=0;u<5;u++){
        int r=roots[u],k=width[r];
        for(U h=0;h<16384;h++){
            low[r][h]=extra(h,r,k,8-k);
            high[r][h]=extra(h<<14,r,k,8-k);
        }
    }
    for(int t=2;t<=3;t++)for(int j=t;j<8;j++)join[t]|=((1u<<t)-1)<<bits(j);
    for(U g=0;g<=MASK7;g++){
        Z s=0;
        for(int u=0;u<5;u++){
            int r=roots[u],k=width[r];
            int slot=labels[r][g&((1u<<bits(r))-1)];
            if(!slot)continue;
            int a=flag(g,r,r);
            Z *v=gram[slot]+a*dim[r];
            for(int j=(r+2*k==8);j<=k;j++){
                int b=flag(g,r,r+k-j);
                s+=v[b]*choose(k,j)*choose(39-r-k,k-j);
            }
        }
        for(int t=2;t<=3;t++)if(!(g&((1u<<bits(t))-1))){
            for(int k=0;k<=7-t;k++){
                if(k){
                    U need=((1u<<t)-1)<<bits(t+k-1);
                    if((g&need)!=need)break;
                }
                if(!local_score(g,t,k,&s)){invalid[g]=1;break;}
            }
        }
        prefix[g]=s;
    }
    for(int i=1;i<=blocks;i++){
        for(int u=0;u<5;u++){
            int r=roots[u],k=width[r];
            if(r+2*k!=8)continue;
            for(int m=0;m<(1<<bits(r));m++)if(labels[r][m]==i){
                int c=choose(39-r-k,k);
                for(int j=0;j<dim[r]*dim[r];j++)gram[i][j]*=c;
            }
        }
    }
}
static inline int endflag(U g,int r){return idx[r][low[r][g&16383]|high[r][g>>14]];}
static inline Z score(U g){
    if(invalid[g&MASK7])abort();
    Z v=prefix[g&MASK7];
    int slot;
    if((slot=labels[6][g&32767]))v+=gram[slot][((g>>15)&63)*64+((g>>21)&63)];
    if((slot=labels[4][g&63]))v+=gram[slot][idx[4][(g>>6)&511]*272+endflag(g,4)];
    if((slot=labels[2][g&1]))v+=gram[slot][idx[2][g&1023]*120+endflag(g,2)];
    if((slot=labels[0][0]))v+=gram[slot][idx[0][g&63]*11+endflag(g,0)];
    if(!(g&1)&&(g&join[2])==join[2]&&!local_score(g,2,6,&v))abort();
    if(!(g&7)&&(g&join[3])==join[3]&&!local_score(g,3,5,&v))abort();
    return v;
}
static void arrange(U g,int k,U left){
    if(k==8){
        U h=g^MASK8;
        visited[g>>3]|=(uint8_t)(1u<<(g&7));
        visited[h>>3]|=(uint8_t)(1u<<(h&7));
        choices+=2;
        if(ok)total+=score(g)+score(h);
        return;
    }
    for(U rest=left;rest;rest&=rest-1){
        int i=__builtin_ctz(rest);
        order[k]=i;
        U row=0;
        for(int j=0;j<k;j++)row|=(U)edge[i][order[j]]<<j;
        arrange(g|(row<<bits(k)),k+1,left^(1u<<i));
    }
}
static int avoids(void){
    for(int a=0;a<8;a++)for(int b=0;b<a;b++){
        int first=-1,same=1;
        for(int i=0;i<8;i++)if(i!=a&&i!=b){
            int d=0;
            for(int j=0;j<8;j++)if(j!=a&&j!=b)d+=edge[i][j];
            if(first==-1)first=d;
            if(d!=first){same=0;break;}
        }
        if(same)return 0;
    }
    return 1;
}
int main(void){
    prepare();build_prefix();
    for(representative=0;representative<=MASK8;representative++){
        if(visited[representative>>3]&(1u<<(representative&7)))continue;
        classes++;
        for(int i=1;i<8;i++)for(int j=0;j<i;j++)
            edge[i][j]=edge[j][i]=(representative>>(bits(i)+j))&1;
        ok=avoids();total=0;choices=0;
        arrange(0,0,255u);
        if(choices!=80640)abort();
        if(ok){
            if(total>=0){
                printf("FAIL. Graph %u has sum ",representative);decimal(total);puts(".");
                return 1;
            }
            if(!admissible||total>largest){largest=total;largest_graph=representative;}
            admissible++;scored+=choices;
        }
    }
    for(U i=0;i<sizeof visited;i++)if(visited[i]!=255)abort();
    if(!admissible)return 2;
    printf("Covered %u labelled graphs in %u classes.\n",MASK8+1,classes);
    printf("Scored %u outcomes in %u admissible classes.\n",scored,admissible);
    printf("Largest sum ");decimal(largest);printf(" at graph %u.\n",largest_graph);
    puts("PASS. All global sums are negative.");
    return 0;
}
