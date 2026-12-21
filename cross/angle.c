/* Registry-independent second check of the tree angle cover.  Complex matrices
   use integer numerators and exact positive row denominators.  Splits round
   every positive weight down. Compile without -DNDEBUG or unsafe flags. */
#include <stdint.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions are required
#endif
#ifdef _WIN32
#define PUBLIC __declspec(dllexport)
#else
#define PUBLIC __attribute__((visibility("default")))
#endif
typedef int64_t I;
typedef __int128 X;
#define Q (((I)1)<<59)
#define CAP (10*Q)
static I quo(X v,I d){
  assert(d>0);
  X t=v/d;  /* C truncates the signed result towards zero */
  assert(t>=-CAP && t<=CAP);
  return (I)t;
}
/* last axis is real,imaginary. m rows of length n, C-order */
PUBLIC void fourier(int m,int n,const I *w,const I *d,const I *z,I *dest){
  assert(n>0 && n<=51 && m>0);
  for(int j=0;j<n;j++){
    X s=0;for(int k=0;k<2*n;k++){X h=w[j*2*n+k];s+=h<0?-h:h;}
    assert(s<((X)1<<64));
  }
  for(int i=0;i<m;i++,z+=2*n,dest+=2*n){
    int nz=0;
    for(int k=0;k<2*n;k++){assert(z[k]>=-CAP && z[k]<=CAP);nz|=(z[k]!=0);}
    for(int j=0;j<n;j++){
      if(!nz){dest[2*j]=0;dest[2*j+1]=0;continue;}
      X re=0,im=0;
      for(int a=0;a<2*n;a+=2){
        const I *p=w+j*2*n+a;
        re+=(X)p[0]*z[a]-(X)p[1]*z[a+1];
        im+=(X)p[1]*z[a]+(X)p[0]*z[a+1];
      }
      dest[2*j]=quo(re,d[j]);dest[2*j+1]=quo(im,d[j]);
    }
  }
}
/* Only nonzero part of the row is visited. Each input row now has one channel. */
PUBLIC void halfcube(int m,int n,const I *w,const I *z,I *dest){
  assert(m>0 && n>0 && n<=51);
  for(int j=0;j<n;j++){
    const I *u=w+j*n;
    I sum=0;int a=0,b=n;
    for(int k=0;k<n;k++){assert(u[k]>=0 && u[k]<=Q-sum);sum+=u[k];}
    assert(sum>Q-52);
    while(!u[a])a++;while(!u[b-1])b--;
    for(int i=0;i<m;i++){
      X x=0;
      const I *v=z+i*n;
      for(int k=a;k<b;k++)x+=(X)u[k]*v[k];
      /* All inputs have absolute value <= CAP, preserved by induction. */
      dest[i*n+j]=(I)(x/Q);
    }
  }
}
PUBLIC int covers(int count,const I *h,I t){
  assert(0<t && t<Q);
  for(int j=0;j<count;j++,h+=3){
    I a=h[0]+t,c=h[2]+t,b=h[1];
    if(a<0 || c<0 || (X)b*b>(X)a*c)return 0;
  }
  return 1;
}
