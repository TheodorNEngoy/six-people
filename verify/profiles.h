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
static void show(const Graph*g,int n){
  int v[45]={1,n};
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
        }
      }
    }
  }
  for(int t=0;t<45;t++)printf("%d%c",v[t],t==44?'\n':' ');
}

