// Scalar evaluation of the reflected 20-site Shu foot stencil.
// [rhs,widths,extrapolated,footStart] = feet20_mex(old,cfg,targets,level)
#include "mex.h"
#include <algorithm>
#include <cmath>
#include <climits>

#if defined(_MSC_VER)
#pragma float_control(precise, on, push)
#pragma fp_contract(off)
#elif defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif

namespace {
const char *const id = "Shu:feet20";
const mxArray *field(const mxArray *s, const char *name) {
    if (!mxIsStruct(s) || mxGetNumberOfElements(s)!=1)
        mexErrMsgIdAndTxt(id,"Expected a scalar structure for field %s.",name);
    const mxArray *a=mxGetField(s,0,name);
    if (!a || mxIsSparse(a) || mxIsComplex(a) || !mxIsNumeric(a))
        mexErrMsgIdAndTxt(id,"Missing or invalid real full field %s.",name);
    return a;
}

double scalar(const mxArray *s, const char *name) {
    const mxArray *a=field(s,name);
    if (mxGetNumberOfElements(a)!=1 || !std::isfinite(mxGetScalar(a)))
        mexErrMsgIdAndTxt(id,"Expected a finite scalar for %s.",name);
    return mxGetScalar(a);
}

const double *matrix(const mxArray *a, mwSize m, mwSize n, const char *name) {
    if (!mxIsDouble(a) || mxIsComplex(a) || mxIsSparse(a) ||
        mxGetNumberOfDimensions(a)!=2 || mxGetM(a)!=m || mxGetN(a)!=n)
        mexErrMsgIdAndTxt(id,"Invalid real double matrix %s.",name);
    return mxGetPr(a);
}

inline int wrap(int i,int N) {
    return i<0 ? i+N : (i>=N ? i-N : i);
}

template<class Owner>
void evaluate(const Owner *owner, const double *u, const double *modes,
              const double *blocks, int N, int K, int donor, double fraction, int radius,
              const double *P, const double *l1, const double *targets,
              const double *level, mwSize n, double *rhs, double *widths,
              mxLogical *extrapolated, double *footStart) {
    const double d=std::abs(fraction);
    const double nan=mxGetNaN();
    for (mwSize j=0; j<n; ++j) {
        const double x=targets[j], ell=level[j];
        if (!(x>=1 && x<=N && x==static_cast<int>(x) &&
              ell>=1 && ell<=K && ell==static_cast<int>(ell)))
            mexErrMsgIdAndTxt(id,"Invalid target or kernel index at row %llu.",
                             static_cast<unsigned long long>(j+1));
        const int i=wrap(static_cast<int>(x)-1+donor,N);
        const double code=owner[i];
        if (!(code>=1 && code<=K+2 && code==static_cast<int>(code)))
            mexErrMsgIdAndTxt(id,"Invalid owner code at donor %d.",i+1);
        if (code>K) {
            // K+1 is the independent P1 trace. K+2 is the FV mean.
            rhs[j]=modes[i];
            if (code==K+1) {
                const double slope=2.0*modes[N+i];
                const double change=slope*fraction;
                rhs[j]=modes[i]+change;
            }
            if (footStart) footStart[j]=nan;
        } else {
            // In reflected coordinates the candidate visits decreasing cell IDs.
            int left=0,right=0;
            while (left<19 && owner[wrap(i+left+1,N)]<=K) ++left;
            while (right<19 && owner[wrap(i-right-1,N)]<=K) ++right;
            const bool edge=(right==0);
            const double pref=1.0-blocks[i]-blocks[N+i];
            if (!(pref>=-19 && pref<=0 && pref==static_cast<int>(pref)))
                mexErrMsgIdAndTxt(id,"Invalid RBF support at donor %d.",i+1);
            int k=(std::min)(20,left+right+1), a=0;
            const double *weights=nullptr;
            for (; k>=4; --k) {
                const int nominal=-((k-1)/2);
                const int lo=(std::max)((std::max)(-left,nominal-radius),int(!edge)-k+1);
                const int hi=(std::min)((std::min)(0,right-k+1),nominal+radius);
                if (lo>hi) continue;
                const int preferred=(std::min)(hi,(std::max)(lo,k==20 ? int(pref) : nominal));
                for (int delta=0; delta<=hi-lo && !weights; ++delta) {
                    for (int sign=-1; sign<=1; sign+=2) {
                        a=preferred+sign*delta;
                        if (a<lo || a>hi || std::abs(a-nominal)>radius ||
                            std::abs(a+0.5*(k-1)-d)>radius) continue;
                        if (edge) {
                            if (a+k-1!=0 || d>0.5) continue;
                        } else if (d<a || d>a+k-1) continue;
                        // Zero-based column. The true RK1 foot occupies MATLAB slot 5.
                        const mwSize col=mwSize(ell)-1+mwSize(K)*((k-1)-20*a+20*20*4);
                        if (l1[col]>0 && l1[col]<10) {
                            weights=P+20*col;
                            break;
                        }
                    }
                }
                if (weights) break;
            }
            if (!weights)
                mexErrMsgIdAndTxt(id,"N=%d, target %d, donor %d: no same-side stencil for kernel %d.",
                                 N,int(x),i+1,int(ell));
            const double center=u[i];
            double val=0.0;
            int m=wrap(i-a,N);
            for (int t=0; t<k; ++t) {
                const double difference=u[m]-center;
                const double term=weights[t]*difference;
                val=val+term;
                if (--m<0) m=N-1;
            }
            rhs[j]=center+val;
            if (widths) widths[j]=k;
            if (footStart) footStart[j]=1-k-a;
            if (extrapolated) extrapolated[j]=(a+k-1==0);
        }
        if (!std::isfinite(rhs[j]))
            mexErrMsgIdAndTxt(id,"Nonfinite foot value at target %d.",int(x));
    }
}
} // namespace

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    if (nrhs!=4 || nlhs<1 || nlhs>4)
        mexErrMsgIdAndTxt(id,"Use [rhs,widths,extrapolated,footStart]=feet20_mex(old,cfg,targets,level).");
    const mxArray *old=prhs[0], *cfg=prhs[1];
    const double count=scalar(cfg,"N"), offset=scalar(cfg,"donor");
    const double fraction=scalar(cfg,"fraction"), radius=scalar(cfg,"footRadius");
    const double orders=scalar(cfg,"nOrders");
    if (orders<1 || orders>INT_MAX-2 || orders!=std::floor(orders))
        mexErrMsgIdAndTxt(id,"Invalid Shu kernel count.");
    const int K=int(orders);
    if (count<20 || count>INT_MAX/2 || count!=std::floor(count) ||
        std::abs(offset)>=count || offset!=std::floor(offset) ||
        !(fraction>=-0.5 && fraction<0) || radius<0 || radius>20 || radius!=std::floor(radius))
        mexErrMsgIdAndTxt(id,"Invalid grid, donor displacement, left-half fraction or shift limit.");
    const int N=int(count);
    const mwSize n=mxGetNumberOfElements(prhs[2]);
    const double *targets=matrix(prhs[2],n,1,"targets");
    const double *level=matrix(prhs[3],n,1,"level");
    const double *u=matrix(field(old,"values"),N,1,"old.values");
    const double *modes=matrix(field(old,"modes"),N,2,"old.modes");
    const double *blocks=matrix(field(old,"blocks"),N,3,"old.blocks");
    const mxArray *owners=field(old,"owner");
    if (mxGetNumberOfElements(owners)!=count || (!mxIsUint8(owners) && !mxIsDouble(owners)))
        mexErrMsgIdAndTxt(id,"old.owner must contain N uint8 or double entries.");
    const mxArray *norms=field(cfg,"weightNorm");
    const mwSize cols=mxGetNumberOfElements(norms);
    if (cols<mwSize(K)*20*20*5 || !mxIsDouble(norms))
        mexErrMsgIdAndTxt(id,"Incompatible Shu weight norm table.");
    const double *l1=mxGetPr(norms);
    const double *P=matrix(field(cfg,"point"),20,cols,"cfg.point");
    plhs[0]=mxCreateDoubleMatrix(n,1,mxREAL);
    double *rhs=mxGetPr(plhs[0]), *widths=nullptr, *footStart=nullptr;
    mxLogical *extrapolated=nullptr;
    if (nlhs>1) {
        plhs[1]=mxCreateDoubleMatrix(n,1,mxREAL);
        widths=mxGetPr(plhs[1]);
    }
    if (nlhs>2) {
        plhs[2]=mxCreateLogicalMatrix(n,1);
        extrapolated=mxGetLogicals(plhs[2]);
    }
    if (nlhs>3) {
        plhs[3]=mxCreateDoubleMatrix(n,1,mxREAL);
        footStart=mxGetPr(plhs[3]);
    }
    if (mxIsUint8(owners)) {
        evaluate(static_cast<const unsigned char *>(mxGetData(owners)),u,modes,blocks,
                 N,K,int(offset),fraction,int(radius),P,l1,targets,level,n,rhs,widths,extrapolated,footStart);
    } else {
        evaluate(mxGetPr(owners),u,modes,blocks,N,K,int(offset),fraction,int(radius),
                 P,l1,targets,level,n,rhs,widths,extrapolated,footStart);
    }
}

#if defined(_MSC_VER)
#pragma float_control(pop)
#endif
