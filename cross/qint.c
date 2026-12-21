/* Fixed point, direct gate simulation for the second implementation.
   All summations except dot products and the exterior sum fit in int64.
   Correctness and error bounds in NOTES.md. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
typedef int64_t I;
typedef __int128 W;
typedef struct {I r,i;} Z;
enum {F=54};
#define S (((I)1)<<F)
_Static_assert((-3>>1)==-2 && sizeof(Z)==16 && sizeof(W)==16,"layout");
static I floor54(W x){
    x>>=F;
    if(x<INT64_MIN || x>INT64_MAX)abort();
    return (I)x;
}
static Z multiply(Z a,Z b){
    return (Z){floor54((W)a.r*b.r-(W)a.i*b.i),floor54((W)a.r*b.i+(W)a.i*b.r)};
}
static void rotate(Z *v,int l,int nbits,Z c){
    for(int k=0;k<nbits;k++){
        int b=1<<k;
        for(int t=0;t<l;t+=2*b)for(int i=t;i<t+b;i++){
            int j=i+b;Z x=v[i],y=v[j];
            /* c = cos(beta) + i sin(beta) */
            v[i]=(Z){floor54((W)c.r*x.r+(W)c.i*y.i),floor54((W)c.r*x.i-(W)c.i*y.r)};
            v[j]=(Z){floor54((W)c.r*y.r+(W)c.i*x.i),floor54((W)c.r*y.i-(W)c.i*x.r)};
        }
    }
}
/* The shell basis index x is fixed at the input of this subcircuit.
   p,q,r contain the first three cost phases. The first (p) omits
   edges internal to the shell, accounted for in finish(). */
PUB void evolve(int a,int b,I u,const Z *p,const Z *q,const Z *r,const Z *mix,Z *out){
    int A=1<<a,B=1<<b,L=A*B;
    Z *U=(Z*)calloc((size_t)L*B,sizeof(Z));if(!U)abort();
    for(int x=0;x<B;x++){
        Z *v=U+L*x;
        for(int j=x*A;j<x*A+A;j++)v[j]=multiply(p[j],(Z){u,0});
        rotate(v,L,a+b,mix[0]);
        for(int j=0;j<L;j++)v[j]=multiply(v[j],q[j]);
        rotate(v,L,a,mix[1]);
        for(int j=0;j<L;j++)v[j]=multiply(v[j],r[j&(A-1)]);
        rotate(v,L,a,mix[2]);
        for(int j=0;j<L;j++)if(llabs(v[j].r)>S+10000||llabs(v[j].i)>S+10000)abort();
    }
    for(int x=0;x<B;x++)for(int y=0;y<B;y++){
        W f=0,g=0;Z *v=U+L*x,*w=U+L*y;
        for(int j=0;j<L;j++){
            W r0=(W)v[j].r*w[j].r+(W)v[j].i*w[j].i;
            W i0=(W)v[j].r*w[j].i-(W)v[j].i*w[j].r;
            if(((j^(j>>1))&1)==0){f+=r0;g+=i0;}else{f-=r0;g-=i0;}
        }
        out[B*x+y]=(Z){floor54(f),floor54(g)};
    }
    free(U);
}
/* key[x,y] is the base-3 encoding of x-y. c[h,t] is the cosine for
   exterior mask h and key t, with scaling S. Output is <Z0 Z1>*S. */
PUB void finish(int b,int T,int count,const Z *out,const Z*ph,const int *key,
                const I*c,const unsigned char *ext,I*ans){
    int B=1<<b;
    I *w=(I*)calloc(T,sizeof(I)),*v=(I*)malloc(T*sizeof(I));
    if(!w||!v)abort();
    for(int j=0;j<B*B;j++)w[key[j]]+=multiply(out[j],ph[j]).r;
    for(int h=0;h<count;h++){
        memcpy(v,w,T*sizeof(I));
        for(int j=0;j<16;j++){
            int m=ext[16*h+j];if(m==0)continue;
            const I *row=c+T*m;
            for(int t=0;t<T;t++)v[t]=floor54((W)v[t]*row[t]);
        }
        W z=0;for(int t=0;t<T;t++)z+=v[t];z>>=b;
        if(z>S+4300000||z<-(S+4300000))abort();
        ans[h]=(I)z;
    }
    free(v);free(w);
}
