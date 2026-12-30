// Ellipse native norm. Gather each anchored stencil directly into its
// factor product; no replicated 20 x 20 x N array for the first screen.
#include "mex.h"
#include "blas.h"
#include <cmath>
#include <cstddef>
#include <immintrin.h>
namespace {
constexpr ptrdiff_t K=20;
const double *matrix(const mxArray *x, mwSize n) {
    if (!mxIsDouble(x)||mxIsSparse(x)||mxIsComplex(x)||mxGetNumberOfElements(x)!=n)
        mexErrMsgIdAndTxt("Burgers:detector","Invalid real matrix.");
    return mxGetDoubles(x);
}
inline ptrdiff_t checked(double v,ptrdiff_t n) {
    if (!(v>=1 && v<=n) || v!=static_cast<ptrdiff_t>(v))
        mexErrMsgIdAndTxt("Burgers:detector","Invalid index.");
    return static_cast<ptrdiff_t>(v)-1;
}
template<bool fused> inline void small(const double *a,const double *f,double *y) {
    __m256d acc[5];
    for (int j=0;j<5;j++) acc[j]=_mm256_setzero_pd();
    for (int k=0;k<K;k++) {
        const __m256d x=_mm256_set1_pd(f[k]);
        for(int j=0;j<5;j++) {
            const __m256d v=_mm256_loadu_pd(a+20*k+4*j);
            acc[j]=fused?_mm256_fmadd_pd(v,x,acc[j]):_mm256_add_pd(acc[j],_mm256_mul_pd(v,x));
        }
    }
    for(int j=0;j<5;j++) _mm256_storeu_pd(y+4*j,acc[j]);
}
}
void mexFunction(int nl,mxArray **out,int nr,const mxArray **in) {
    if(nr!=6 || nl!=2) mexErrMsgIdAndTxt("Burgers:detector","Use [B,vary]=detector_mex(u,idx,groups,A,rows,mode).");
    const ptrdiff_t N=mxGetNumberOfElements(in[0]), n=mxGetNumberOfElements(in[4]);
    const ptrdiff_t ng=mxGetNumberOfElements(in[3])/(K*K);
    const double *u=matrix(in[0],N), *ix=matrix(in[1],N*K), *g=matrix(in[2],N);
    const double *A=matrix(in[3],ng*K*K), *rows=matrix(in[4],n);
    const int mode=static_cast<int>(*matrix(in[5],1));
    if(N!=4000 || mxGetM(in[1])!=N || mode<0 || mode>3)
        mexErrMsgIdAndTxt("Burgers:detector","Invalid grid or product mode.");
    out[0]=mxCreateUninitNumericMatrix(K,n,mxDOUBLE_CLASS,mxREAL);
    out[1]=mxCreateLogicalMatrix(n,1);
    double *B=mxGetDoubles(out[0]); auto *vary=mxGetLogicals(out[1]);
    const ptrdiff_t one=1; const double alpha=1., beta=0.;
    for(ptrdiff_t j=0;j<n;++j) {
        const ptrdiff_t i=checked(rows[j],N), page=checked(g[i],ng);
        const double *a=A+K*K*page;
        double f[K]; f[0]=u[checked(ix[i],N)];
        bool v=false;
        for(ptrdiff_t k=1;k<K;++k) {
            const double x=u[checked(ix[i+N*k],N)];
            f[k]=x-f[0]; v|=x!=f[0];
        }
        vary[j]=v;
        double *y=B+K*j;
        switch(mode){
            case 0: small<false>(a,f,y); break;
            case 1: dgemv("N",&K,&K,&alpha,a,&K,f,&one,&beta,y,&one);break;
            case 2: dgemm("N","N",&K,&one,&K,&alpha,a,&K,f,&K,&beta,y,&K);break;
            case 3: small<true>(a,f,y);break;
        }
    }
}
