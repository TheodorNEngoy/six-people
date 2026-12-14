/* Counts in size order. Within order 4 the types have sorted degree
   strings 0000, 0011, 0112, 0222, 1113, 1111, 1122, 1223, 2233, 3333.
   The missing 2222 would be an induced C4 and triggers a failure. */
static int four(int a,int b,int c,int d){
 int deg[4]={0};
 ++deg[a];++deg[b];++deg[c];++deg[d];
 switch(a+b+c+d){
   case 0:return 8;
   case 2:return 9;
   case 4:return deg[0]?10:13;
   case 6:return deg[0]?11:deg[3]?12:14;
   case 8:if(deg[2]==4)abort();return 15;
   case 10:return 16;
   case 12:return 17;
 }
 abort();
}
static inline int edge(const Graph*g,int a,int b){return (g->adj[a]>>b)&1u;}
/* The 27 permissible five-vertex types in increasing order of the minimum
   adjacency bit mask among the 120 permutations. Mark all their images. */
static int types5[1024],initialized=0;
static const int minimum5[27]={0,1,3,7,11,12,13,15,31,63,75,76,77,79,86,87,95,116,117,119,127,223,235,236,239,255,511};
static int position5(int i,int j){return i>j?i*(i-1)/2+j:j*(j-1)/2+i;}
static void relabel5(int t,int k,int used,int *p){
    if(k<5){
        for(int j=0;j<5;j++)if(!(used&ONE(j))){
            p[k]=j;
            relabel5(t,k+1,used|ONE(j),p);
        }
    }else{
        int mask=0;
        for(int i=1;i<5;i++)for(int j=0;j<i;j++)
            if(minimum5[t]&ONE(position5(p[i],p[j])))mask|=ONE(position5(i,j));
        if(mask<minimum5[t]||(types5[mask]&&types5[mask]!=18+t))abort();
        types5[mask]=18+t;
    }
}
static int index5(int mask){
    if(!initialized){
        int p[5];
        for(int t=0;t<27;t++)relabel5(t,0,0,p);
        initialized=1;
    }
    if(!types5[mask])abort();
    return types5[mask];
}
/* Likewise for six-vertex types. The list is checked under every relabelling.
   Any unlisted mask encountered during enumeration fails closed. */
static int types6[32768],ready6=0;
static const int minimum6[90]={1,3,7,11,12,13,15,31,63,75,76,77,79,86,87,95,116,117,119,127,223,235,236,239,255,511,1099,1100,1101,1103,1108,1109,1110,1111,1119,1140,1141,1143,1151,1183,1185,1187,1191,1194,1195,1196,1198,1199,1214,1215,1247,1259,1260,1263,1268,1269,1271,1279,1460,1461,1463,1468,1469,1471,1535,1972,1973,1975,1983,3295,3307,3311,3327,3441,3447,3451,3455,3583,3875,3879,3887,3903,3947,3948,3951,3967,7679,7903,7915,7935};
static void relabel6(int t,int k,int used,int *p){
    if(k<6){
        for(int j=0;j<6;j++)if(!(used&ONE(j))){
            p[k]=j;
            relabel6(t,k+1,used|ONE(j),p);
        }
    }else{
        int mask=0;
        for(int i=1;i<6;i++)for(int j=0;j<i;j++)
            if(minimum6[t]&ONE(position5(p[i],p[j])))mask|=ONE(position5(i,j));
        if(mask<minimum6[t]||(types6[mask]&&types6[mask]!=45+t))abort();
        types6[mask]=45+t;
    }
}
static int index6(int mask){
    if(!ready6){
        int p[6];
        for(int t=0;t<90;t++)relabel6(t,0,0,p);
        ready6=1;
    }
    if(!types6[mask])abort();
    return types6[mask];
}
static void show(const Graph*g,int n){
  int v[135]={1,n};
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int ij=edge(g,i,j);v[2+ij]++;
    for(int a=j+1;a<n;a++){
      int ia=edge(g,i,a),ja=edge(g,j,a);v[4+ij+ia+ja]++;
      for(int b=a+1;b<n;b++){
        int ib=edge(g,i,b),jb=edge(g,j,b),ab=edge(g,a,b);
        v[four(ij+ia+ib,ij+ja+jb,ia+ja+ab,ib+jb+ab)]++;
        int prefix=ij+2*ia+4*ja+8*ib+16*jb+32*ab;
        for(int c=b+1;c<n;c++){
          int code=prefix+64*edge(g,c,i)+128*edge(g,c,j)+256*edge(g,c,a)+512*edge(g,c,b);
          v[index5(code)]++;
          for(int d=c+1;d<n;d++){
            int word=code+1024*edge(g,d,i)+2048*edge(g,d,j)+4096*edge(g,d,a)
                        +8192*edge(g,d,b)+16384*edge(g,d,c);
            v[index6(word)]++;
          }
        }
      }
    }
  }
  for(int t=0;t<135;t++)printf("%d%c",v[t],t==134?'\n':' ');
}

