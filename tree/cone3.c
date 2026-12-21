/* Depth-three edge cones via two-shell extensions. Auxiliary routines are
integer only. Group action permutes the previous outer shell.
*/
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif
typedef uint8_t byte;
typedef int32_t i32;
typedef uint64_t u64;
typedef int64_t i64;
typedef struct {
    int k,g,num,cap,idx,problem;
    const byte *maps;
    byte deg[8];
    byte sel[16];
    byte *out;
    unsigned long long count,orbit;
} Graph;
static inline void emit(Graph *p,int n){
    if(p->problem)return;
    p->count++;
    byte a[16],b[16];int fix=0;
    for(int j=0;j<n;j++){
        byte t=p->sel[j];int i=j;for(;i&&a[i-1]>t;i--)a[i]=a[i-1];
        a[i]=t;
    }
    for(int k=0;k<p->g;k++){
        const byte *m=p->maps+256*k;
        int r=0;
        for(int j=0;j<n;j++){
            byte t=m[a[j]];if(t<a[0])return;
            int i=j;for(;i&&b[i-1]>t;i--)b[i]=b[i-1];b[i]=t;
        }
        for(int j=0;j<n;j++)if(b[j]!=a[j]){r=b[j]-a[j];break;}
        if(r<0)return;
        if(!r)fix++;
    }
    if(!fix || p->g%fix || p->idx>=p->cap){p->problem=1;return;}
    p->orbit+=p->g/fix;
    byte *d=p->out+(size_t)16*(p->idx++);
    memcpy(d,a,n);
    if(n<16)memset(d+n,0,16-n);
}
static void extend(Graph *p,int start,int min,int n){
    int i=start;
    while(i<p->k && !p->deg[i])i++;
    if(i==p->k){emit(p,n);return;}
    if(start!=i)min=0;
    p->deg[i]--;
    int t=1<<i;
    if(t>=min){p->sel[n]=t;extend(p,i,t,n+1);}
    for(int j=i+1;j<p->k;j++)if(p->deg[j]){
        int t1=t+(1<<j);p->deg[j]--;
        if(t1>=min){p->sel[n]=t1;extend(p,i,t1,n+1);}
        for(int h=j+1;h<p->k;h++)if(p->deg[h]){
            int t2=t1+(1<<h);
            if(t2<min)continue;
            p->deg[h]--;p->sel[n]=t2;extend(p,i,t2,n+1);p->deg[h]++;
        }
        p->deg[j]++;
    }
    p->deg[i]++;
}
API int outer(int k,int g,const byte *maps,const byte *deg,int cap,byte *out,u64 *check){
    if(k<0 || k>8 || g<1 || g>128)return -2;
    Graph v={0};v.k=k;v.g=g;v.cap=cap;v.maps=maps;v.out=out;
    for(int i=0;i<k;i++){v.deg[i]=deg[i];if(deg[i]>2)return -4;}
    extend(&v,0,0,0);
    check[0]=v.count;check[1]=v.orbit;
    return v.problem || v.orbit!=v.count ? -1:v.idx;
}
