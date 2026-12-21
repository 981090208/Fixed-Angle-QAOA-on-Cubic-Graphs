/* Fixed point rational Bernstein transformation for cubic-tree upper certificate.
All matrices and controls use S=2^56.  Every arithmetic decision is integral.
Bounds are checked before each operation to rule out overflow of signed 128-bit sums. */
#include <stdint.h>
#include <limits.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif
typedef __int128 i128;
typedef int64_t i64;
#define S (((i64)1)<<56)
static inline i64 rnd(i128 u){
    // floor(u / S + 1/2); signed right shift is arithmetic on this target
    return (i64)((u+(S/2))>>56);
}
static inline i64 ab(i64 t){return t<0?-t:t;}
API int initcheck(void){
    return sizeof(i128)==16 && rnd(-7*(i128)S-1)==-7 && rnd(-3*(i128)S/4)==-1;
}
API i64 complexop(int n,int m,const i64 *a,const i64 *h,i64 *out){
    // a[m,n,2], h[n,n,2], out[m,n,2]. Maximum sum per input fibre is at most 32.
    if(n>52 || n<1 || m<1)return -1;
    for(int i=0;i<2*n*n;i++)if(h[i]<-60*S || h[i]>60*S)return -2;
    i64 peak=0;
    for(int i=0;i<m;i++,a+=2*n,out+=2*n){
        i64 bound=0;
        for(int k=0;k<n*2;k++){
            if(a[k]<-8*S || a[k]>8*S)return -3;
            bound+=ab(a[k]); if(bound>32*S)return -4;
        }
        if(peak<bound)peak=bound;
        if(!bound){
            for(int j=0;j<2*n;j++)out[j]=0;
            continue;
        }
        for(int j=0;j<n;j++){
            const i64 *b=h+2*n*j;
            i128 x=0,y=0;
            for(int k=0;k<2*n;k+=2){
                x+=(i128)b[k]*a[k]-(i128)b[k+1]*a[k+1];
                y+=(i128)b[k]*a[k+1]+(i128)b[k+1]*a[k];
            }
            const i128 limit=8*(i128)S*S;
            if(x < -limit || x>limit || y < -limit || y>limit)return -5;
            out[2*j]=rnd(x);out[2*j+1]=rnd(y);
        }
    }
    return peak;
}
static inline int bad(const i64 *v,i64 t){
    i64 a=t+v[0],b=t+v[2],c=v[1];
    return a<0 || b<0 || (i128)a*b<(i128)c*c;
}
API int testpsd(int n,const i64 *a,i64 t){
    if(t<0 || t>S)return -2;
    int total=0;
    for(int j=0;j<n;j++,a+=3){
        if(a[0]<-9*S || a[0]>9*S || a[1]<-9*S || a[1]>9*S || a[2]<-9*S || a[2]>9*S)return -1;
        total+=bad(a,t);
    }
    return total;
}
API int splitop(int n,int m,const i64 *a,const i64 *b,i64 *out,i64 t){
    if(t<0 || t>S || n<1 || n>52 || m<1)return -1;
    for(int j=0;j<n;j++){
        i64 sum=0;
        for(int k=0;k<n;k++){
            i64 v=b[j*n+k]; if(v<0 || v>S)return -2;
            sum+=v;
        }
        if(ab(sum-S)>n)return -3;
    }
    int nbad=0;
    for(int i=0;i<m;i++,a+=3*n,out+=3*n){
        for(int k=0;k<3*n;k++)if(a[k]<-9*S || a[k]>9*S)return -4;
        for(int j=0;j<n;j++){
            i128 x=0,y=0,z=0;
            const i64 *h=b+j*n;
            for(int k=0;k<n;k++){
                i128 s=h[k];
                x+=s*a[3*k];y+=s*a[3*k+1];z+=s*a[3*k+2];
            }
            // |x|, |y|, |z| <= 9*S*(S+52), so rounding is safe.
            i64 *v=out+3*j;
            v[0]=rnd(x);v[1]=rnd(y);v[2]=rnd(z);
            if(v[0]<-9*S || v[0]>9*S || v[1]<-9*S || v[1]>9*S || v[2]<-9*S || v[2]>9*S)return -5;
            nbad+=bad(v,t);
        }
    }
    return nbad;
}
