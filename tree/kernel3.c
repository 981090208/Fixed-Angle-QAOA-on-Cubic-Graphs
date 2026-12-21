/* Dyadic contraction of one depth-three class. All arithmetic used to
certify the final values is exact integer arithmetic with a fixed error budget.
*/
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif
typedef int64_t l64;
typedef int32_t i32;
typedef __int128 zz;
typedef uint8_t u8;
typedef uint16_t u16;
#define SHIFT 50
#define P ((l64)1<<SHIFT)
typedef struct {l64 a,b;} C;
static inline C mul(C a,C b){
    return (C){((zz)a.a*b.a-(zz)a.b*b.b)>>SHIFT,((zz)a.a*b.b+(zz)a.b*b.a)>>SHIFT};
}
static inline C bar(C v){v.b=-v.b;return v;}
static inline l64 abs64(l64 a){return a>=0?a:-a;}
/* X[y,x] = conditional inner state after first mixer. For given y',y,
K[y',y] is the inner observable. On each outer wire the operator T is one of
seven 2x2 complex blocks depending on the inner bit difference. */
API int contract(int a,int k,const C *X,const C *K,const C *T,const u8 *id,C *Q){
    if(a<2||a>6||k<0||k>8)return 1;
    const int A=1<<a,B=1<<k;
    memset(Q,0,B*B*sizeof(C));
    C line[256],V[256];int js[256];
    for(int u=0;u<A;u++)for(int v=0;v<A;v++){
        C z=K[u*A+v];if(!z.a&&!z.b)continue;
        const u8 *mask=id+(u*A+v)*k;
        for(int x=0;x<B;x++)line[x]=mul(z,X[B*v+x]);
        for(int xp=0;xp<B;xp++){
            C q=bar(X[B*u+xp]);if(!q.a&&!q.b)continue;
            V[0]=(C){P,0};js[0]=0;int n=1;
            for(int j=0;j<k;j++){
                int row=(xp>>j)&1;
                int d=mask[j];if(d>6)return 2;
                if(d==3){
                    if(row)for(int i=0;i<n;i++)js[i]+=(1<<j);
                }else{
                    C b=T[4*d+2*row],c=T[4*d+2*row+1];
                    for(int i=0;i<n;i++){
                        V[i+n]=mul(V[i],c);V[i]=mul(V[i],b);
                        js[i+n]=js[i]+(1<<j);
                    }
                    n*=2;
                }
            }
            for(int i=0;i<n;i++){
                int x=js[i];if(x>xp)continue;
                C r=mul(mul(q,line[x]),V[i]);
                C *f=Q+B*xp+x;
                f->a+=r.a;f->b+=r.b;
            }
        }
    }
    for(int x=0;x<B;x++)for(int y=0;y<=x;y++){
        C d=Q[B*x+y];
        if(abs64(d.a)>P*2 || abs64(d.b)>P*2)return 3;
        if(x==y && abs64(d.b)>300000)return 4;
    }
    return 0;
}
/* d = x'-x has ternary entries. Only one of d,-d is stored.
The coefficients C of the first phase on the internal edges of shell two
are stored separately from the factors cos(r gamma_1) on the third shell. */
static inline int pop(int x){return __builtin_popcount((unsigned)x);}
static inline int grp(int x,int y,int k){
    int r=0;
    for(int j=k-1;j>=0;j--)r=3*r+((x>>j)&1)-((y>>j)&1);
    return r;
}
static inline int cost(int x,uint64_t H){
    int v=0;
    while(H){int k=__builtin_ctzll(H);H&=H-1;v+=((x>>(k/8))^(x>>(k%8)))&1;}
    return v;
}
API int aggregate(int k,int l,const C *Q,const uint64_t *He,const l64 *index,const u8 *masks,
        const C *phase,const l64 *weights,l64 *out){
    if(k<0||k>8)return 1;
    int B=1<<k,R=1;
    for(int i=0;i<k;i++)R*=3;
    R=(R+1)/2;
    int *codes=(int*)malloc(B*B*sizeof(int));
    u16 *F=(u16*)calloc((size_t)B*R,sizeof(u16));
    if(!codes||!F){free(codes);free(F);return 2;}
    for(int x=0;x<B;x++)for(int y=0;y<=x;y++){
        int r=grp(x,y,k);codes[x*B+y]=r;
        if(!(x&y)){
            for(int j=1;j<B;j++)if(pop(j)<=3){
                int z=abs(pop(j&x)-pop(j&y));
                F[j*R+r]=(z==0?0:z==1?1:z==2?17:17*9);
            }
        }
    }
    l64 U[3281];int c[256];u16 ix[3281];
    for(int j=0;j<l;j++){
        memset(U,0,R*sizeof(l64));
        for(int x=0;x<B;x++)c[x]=cost(x,He[j]);
        for(int x=0;x<B;x++)for(int y=0;y<=x;y++){
            int r=codes[x*B+y];
            C a=Q[x*B+y],b=phase[8+c[x]-c[y]];
            l64 v=(l64)(((zz)a.a*b.a-(zz)a.b*b.b)>>SHIFT);
            U[r]+=(x==y?v:v*2);
        }
        for(l64 i=index[j];i<index[j+1];i++){
            const u8 *w=masks+16*i;
            memset(ix,0,R*sizeof(u16));
            for(int h=0;h<16 && w[h];h++){
                const u16 *p=F+R*w[h];
                for(int t=0;t<R;t++)ix[t]+=p[t];
            }
            zz v=0;
            for(int t=0;t<R;t++)v+=(zz)weights[ix[t]]*U[t];
            l64 r=(l64)(v>>(SHIFT+k));
            if(abs64(r)>P+100000000){free(F);free(codes);return 3;}
            out[i]=r;
        }
    }
    free(F);free(codes);return 0;
}
