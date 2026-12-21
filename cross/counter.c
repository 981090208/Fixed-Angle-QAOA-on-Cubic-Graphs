/* Independent checks of the local graph terms. The inputs describe explicit
   graphs, not the summaries in the original certificate. C11, no dependencies. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
typedef uint8_t byte;
typedef uint64_t u64;
typedef struct {int d[30],nb[30][3],adj[30][30],n;} Graph;
static int link2(Graph *g,int u,int v){
    if(u<0||v<0||u==v||u>=30||v>=30||g->d[u]>=3||g->d[v]>=3||g->adj[u][v])return 0;
    g->nb[u][g->d[u]++]=v;g->nb[v][g->d[v]++]=u;
    g->adj[u][v]=g->adj[v][u]=1;return 1;
}
static int cycles(const Graph *g,int end,int v,int count,unsigned seen){
    if(count==6)return g->adj[v][end];
    int r=0;
    for(int i=0;i<g->d[v];i++){
        int u=g->nb[v][i];if(!(seen&(1u<<u)))r+=cycles(g,end,u,count+1,seen|(1u<<u));
    }
    return r;
}
static u64 encode(const Graph *g,int v,int w){
    int order[4],n=0,mask[30]={0},common=0;
    for(int cls=3;cls>=1;cls--){
        for(int i=0;i<g->n;i++){
            if(i==v||i==w)continue;
            if(g->adj[v][i]*2+g->adj[w][i]==cls){
                if(g->d[i]!=3||n>=4)return 0;
                mask[i]=1<<n;order[n++]=i;common+=cls==3;
            }
        }
    }
    int outer[30]={0},freq[2][16]={{0}};
    for(int i=0;i<n;i++){
        int x=order[i];
        for(int j=0;j<3;j++){
            int y=g->nb[x][j];
            if(y==v||y==w)continue;
            if(!mask[y])outer[y]|=mask[x];
            else if(x<y)freq[0][mask[x]|mask[y]]++;
        }
    }
    for(int i=0;i<g->n;i++)if(outer[i])freq[1][outer[i]]++;
    u64 a=common+1;
    for(int j=0;j<2;j++){
        a<<=4;
        for(int i=1;i<16;i++)for(int r=0;r<freq[j][i];r++)a=(a<<4)+i;
    }
    return a;
}
static int potential(const Graph *g,int u,int v,const u64 *keys,const int *vals,int n){
    u64 key=encode(g,u,v);int i=0,j=n;
    while(i<j){int m=(i+j)/2;if(keys[m]<key)i=m+1;else j=m;}
    if(i==n||keys[i]!=key)return 99999999;
    return vals[i]+165*cycles(g,u,v,2,(1u<<u)|(1u<<v));
}
static void addwalks(const Graph *g,int from,int to,int len,int *total,int *extra,int *wc){
    if(len==0)return;
    const int cost[4]={0,1,4,8};
    for(int h=0;h<g->d[to];h++){
        int u=g->nb[to][h];if(u==from)continue;
        wc[(1<<u)|(1<<to)]+=cost[len];*total+=cost[len];
        addwalks(g,to,u,len-1,total,extra,wc);
    }
    if(g->d[to]<3)extra[to]+=cost[len];
}
/* First solve the internal Ising problem by a Walsh transform. Then minimize
   over the new vertices at fixed colors of the second shell. */
PUB int scan(int a,int b,const int *edges,int m,const byte *groups,int cases,
             const u64 *keys,const int *vals,int nkey,int *cost,int *pot){
    if(a<4||a>6||b<0||b>8||cases<1||m<1)return -1;
    Graph g={0};g.n=a+b;
    for(int t=0;t<m;t++)if(!link2(&g,edges[2*t],edges[2*t+1]))return -2;
    int extra[14]={0},wc[16384]={0},total=16,N=1<<(a+b),K=1<<b;
    wc[3]=16;
    addwalks(&g,0,1,3,&total,extra,wc);addwalks(&g,1,0,3,&total,extra,wc);
    int wt=total;
    for(int i=0;i<g.n;i++){
        if(i<a&&g.d[i]!=3)return -3;
        wt+=(3-g.d[i])*extra[i];
    }
    if(wt!=96)return -4;
    for(int h=1;h<N;h*=2)for(int i=0;i<N;i+=2*h)for(int j=i;j<i+h;j++){
        int x=wc[j],y=wc[j+h];wc[j]=x+y;wc[j+h]=x-y;
    }
    int best[256],tail[256][256];
    for(int i=0;i<K;i++){
        best[i]=1000;
        for(int j=0;j<(1<<a);j++){
            int v=(total+wc[(i<<a)|j])/2;
            if(v<best[i])best[i]=v;
        }
        for(int z=1;z<K;z++){
            int delta=0,sum=0;
            for(int h=0;h<b;h++)if(z>>h&1){
                int w=extra[a+h];sum+=w;delta+=(i>>h&1)?w:-w;
            }
            tail[z][i]=(sum-abs(delta))/2;
        }
    }
    for(int t=0;t<cases;t++){
        const byte *z=groups+t*16;Graph h=g;
        int q=0,C[256];memcpy(C,best,K*sizeof(int));
        while(q<16&&z[q]){
            unsigned x=z[q++];
            if(x>=(unsigned)K||h.n>=30)return -5;
            for(int k=0;k<b;k++)if((x>>k&1)&&!link2(&h,k+a,h.n))return -6;
            h.n++;
            for(int i=0;i<K;i++)C[i]+=tail[x][i];
        }
        for(int k=0;k<g.n;k++)if(h.d[k]!=3)return -7;
        for(int k=q;k<16;k++)if(z[k])return -8;
        int ans=C[0];for(int i=1;i<K;i++)if(ans>C[i])ans=C[i];cost[t]=ans;
        int p=4*potential(&h,0,1,keys,vals,nkey);
        for(int u=0;u<2;u++)for(int j=0;j<3;j++){
            int v=h.nb[u][j];if(v!=(1-u))p-=potential(&h,u,v,keys,vals,nkey);
        }
        if(abs(p)>1000000)return -9;
        pot[t]=p;
    }
    return 0;
}
/* Independent numerical cross-check. Columns are cosines for the exterior
   vertices, not bundled by multiplicity. Each coefficient is real. */
PUB void exterior(int terms,int cases,const double *r,const double *C,
        const byte *groups,double *result){
    double *row=(double*)malloc(terms*sizeof(double));
    for(int j=0;j<cases;j++){
        memcpy(row,r,terms*sizeof(double));const byte* z=groups+j*16;
        for(int i=0;i<16&&z[i];i++){
            const double *p=C+(int)z[i]*terms;
            for(int l=0;l<terms;l++)row[l]*=p[l];
        }
        double x=0.;for(int l=0;l<terms;l++)x+=row[l];result[j]=x;
    }
    free(row);
}
