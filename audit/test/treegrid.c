/* Evaluate the tree correlations at each point of a product of unit roots.
   All arithmetic is in F_P, P = 1 mod 1260.  We never multiply two residues
   without reducing before a further product.  P < 2^28, hence even the sum
   of 64 pair-products fits signed 64 bits. */
#include <stdint.h>
#include <assert.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint32_t U;
typedef uint64_t B;
static inline U mul(U a,U b){return ((B)a*b)%P;}
static inline U neg(U a){return a?P-a:0;}
static inline U add(U a,U b){U c=a+b;return c>=P?c-P:c;}
static inline U half(U a){return ((a&1)?a+P:a)>>1;}
static U power(U a,U k){
 U out=1;
 for(;k;k>>=1,a=mul(a,a))if(k&1)out=mul(a,out);
 return out;
}
/* A history digit is ket bit + twice bra bit.  Across the branch edge the
   cost is one when the adjacent bits disagree.  Each bit transform is the
   2x2 matrix (1,z;z,1), with z=exp(-i gamma) on ket, and exp(+i gamma)
   on bra.  This is independent of any symbolic convolution. */
static inline void contract(U*X,int n,const U*phase){
 for(int skip=1,d=0;skip<n;skip*=2,d++){
  U z=phase[d];
  for(int j=0;j<n;j+=2*skip)for(int k=j;k<j+skip;k++){
   U x=X[k],y=X[k+skip];
   X[k]=add(x,mul(y,z)); X[k+skip]=add(y,mul(x,z));
  }
 }
}
static inline void mixer(U w,U*v){
 U iw=power(w,P-2);
 U c=half(add(iw,w)),s=half(add(iw,neg(w)));
 v[0]=mul(c,c);v[1]=mul(s,c);v[2]=neg(v[1]);v[3]=neg(mul(s,s));
}
static inline U sumdot(const U*a,const U*b){
 B s=0;
 for(int i=0;i<64;i++)s+=(B)a[i]*b[i];
 return s%P;
}
static inline U weighted(U v,U child){return mul(v,mul(child,child));}
API void trees(const U*g1,const U*w1,const U*g2,const U*w2,const U*g3,U I,U*data) {
 assert(mul(I,I)==P-1);
 U phase[6],b1[4],b2[4],H1[4],H2[16],H3[64],V[64],Z[64],Y[64],CZ[64],CY[64];
 for(int i=0;i<60;i++){
  phase[0]=power(g1[i],P-2);phase[1]=g1[i];
  H1[0]=H1[3]=half(1);H1[1]=H1[2]=0;
  contract(H1,4,phase);
  for(int j=0;j<15;j++){
   mixer(w1[j],b1);
   for(int k=0;k<28;k++){
    phase[2]=power(g2[k],P-2);phase[3]=g2[k];
    for(int x=0;x<16;x++){
     U d=x>>2;
     H2[x]=(d==0||d==3)?weighted(half(b1[(x&3)^d]),H1[x&3]):0;
    }
    contract(H2,16,phase);
    for(int t=0;t<7;t++){
     mixer(w2[t],b2);
     for(int x=0;x<64;x++){
      int v=x&3,w=(x>>2)&3,u=x>>4;
      V[x]=half(mul(b1[v^w],b2[w^u]));
     }
     for(int l=0;l<9;l++){
      phase[4]=power(g3[l],P-2);phase[5]=g3[l];
      for(int x=0;x<64;x++) H3[x]=(x<16||x>=48)?weighted(V[x],H2[x&15]):0;
      contract(H3,64,phase);
      /* At either endpoint of the root edge insert Z_bra,ket or Y_bra,ket. */
      for(int x=0;x<64;x++){
       U h=weighted(V[x],H3[x]);int v=x>>4;
       CZ[x]=Z[x]=(v==0)?h:(v==3)?neg(h):0;
       CY[x]=Y[x]=(v==1)?neg(mul(h,I)):(v==2)?mul(h,I):0;
      }
      contract(CZ,64,phase);
      contract(CY,64,phase);
      *data++=sumdot(Z,CZ);
      *data++=sumdot(Z,CY);
      *data++=sumdot(Y,CY);
     }
    }
   }
  }
 }
}
