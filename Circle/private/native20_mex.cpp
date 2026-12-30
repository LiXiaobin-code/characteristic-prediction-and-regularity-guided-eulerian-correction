// MEX cache for the unit circle. The columns of Q are stored as three 20 x 20
// dense factors. Apply each factor to the same detrended stencils as MATLAB.
// Full mode uses MATLAB's BLAS and vecnorm. Pack mode returns just the data.
#include "mex.h"
#include "blas.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>

namespace {
constexpr ptrdiff_t K=20, block=4096;
bool denseReal(const mxArray *a) {
    return mxIsDouble(a) && !mxIsComplex(a) && !mxIsSparse(a);
}
}
void mexFunction(int nl, mxArray *out[], int nr, const mxArray *in[]) {
    if(nr!=3 || nl!=2 || !denseReal(in[0]) || !denseReal(in[1]) || !denseReal(in[2]))
        mexErrMsgIdAndTxt("Shu:args","Expected [A,varying]=native20_mex(u,orig,Q).");
    const ptrdiff_t n=static_cast<ptrdiff_t>(mxGetNumberOfElements(in[0]));
    const bool pack=mxIsEmpty(in[2]);
    if(n!=20000 || mxGetNumberOfElements(in[1])!=n ||
       (!pack && mxGetNumberOfElements(in[2])!=3*K*K))
        mexErrMsgIdAndTxt("Shu:size","Expected the 20000-node circle with three factors.");
    const double *u=mxGetDoubles(in[0]), *o=mxGetDoubles(in[1]), *Q=mxGetDoubles(in[2]);
    out[0]=mxCreateUninitNumericMatrix(pack?K:n,pack?n:3,mxDOUBLE_CLASS,mxREAL);
    out[1]=mxCreateLogicalMatrix(n,1);
    auto *var=mxGetLogicals(out[1]);
    double *res=mxGetDoubles(out[0]);
    double *buf=pack?nullptr:static_cast<double*>(mxMalloc(sizeof(double)*K*block));
    const double one=1.0,zero=0.0;
    for(ptrdiff_t a=0;a<n;a+=block){
        const ptrdiff_t cnt=std::min(block,n-a);
        double *F=pack ? res+K*a : buf;
        for(ptrdiff_t r=0;r<cnt;++r){
            const ptrdiff_t i=a+r;
            if(o[i]!=-9.0 && o[i]!=-10.0)
                mexErrMsgIdAndTxt("Shu:offset","Unexpected stencil offset.");
            ptrdiff_t j=i+static_cast<ptrdiff_t>(o[i]);
            if(j<0) j+=n;
            const double base=u[j]; double *col=F+K*r;
            col[0]=base;
            bool any=false;
            for(ptrdiff_t t=1;t<K;++t){
                if(++j==n) j=0;
                col[t]=u[j]-base;
                any=any || u[j]!=base;
            }
            var[i]=any;
        }
        if(pack) continue;
        mxArray *mat=mxCreateUninitNumericMatrix(K,cnt,mxDOUBLE_CLASS,mxREAL);
        for(ptrdiff_t v=0;v<3;++v){
            dgemm("N","N",&K,&cnt,&K,&one,Q+v*K*K,&K,F,&K,&zero,mxGetDoubles(mat),&K);
            mxArray *norms=nullptr;
            if(mexCallMATLAB(1,&norms,1,&mat,"vecnorm")!=0 ||
               mxGetNumberOfElements(norms)!=cnt || !denseReal(norms))
                mexErrMsgIdAndTxt("Shu:vecnorm","Unexpected vecnorm result.");
            const double *p=mxGetDoubles(norms);
            double *y=res+v*n+a;
            for(ptrdiff_t j=0;j<cnt;++j) y[j]=std::max(p[j],1.e-150);
            mxDestroyArray(norms);
        }
        mxDestroyArray(mat);
    }
    if(buf) mxFree(buf);
}
