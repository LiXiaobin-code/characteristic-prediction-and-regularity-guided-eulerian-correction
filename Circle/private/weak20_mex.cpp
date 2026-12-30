// Shu P1-DG / P0-FV patch, iterative backward Euler branch (mu < .005).
// [q,b,budget,net,maxRes,maxIt] = weak20_mex(q,b,dg,left,right,stage2,
//                                         gL,gR,mL,mR,c,mu,h,sigma,M)
#include "mex.h"
#include <algorithm>
#include <cmath>
#include <climits>
#include <cstring>

#if defined(_MSC_VER)
#pragma float_control(precise, on, push)
#pragma fp_contract(off)
#elif defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif

namespace {
const char *const id="Shu:weak20";

const double *matrix(const mxArray *a,mwSize m,mwSize n,const char *name) {
    if (!mxIsDouble(a) || mxIsSparse(a) || mxIsComplex(a) ||
        mxGetNumberOfDimensions(a)!=2 || mxGetM(a)!=m || mxGetN(a)!=n)
        mexErrMsgIdAndTxt(id,"Expected a real full double matrix for %s.",name);
    return mxGetPr(a);
}

double scalar(const mxArray *a,const char *name) {
    const double v=*matrix(a,1,1,name);
    if (!std::isfinite(v)) mexErrMsgIdAndTxt(id,"Nonfinite %s.",name);
    return v;
}

const mxLogical *mask(const mxArray *a,mwSize n,const char *name) {
    if (!mxIsLogical(a) || mxIsSparse(a) || mxGetM(a)!=n || mxGetN(a)!=1)
        mexErrMsgIdAndTxt(id,"Expected a full logical column for %s.",name);
    return mxGetLogicals(a);
}

struct Patch {
    int n,nb;
    int *left,*right,*L,*R;
    const mxLogical *dg;
    double sigma;
    double *trans,*both,*flux,*moment,*dq,*db;

    // Exterior means replace the self-index placeholders in the limiter.
    void limit(const double *q,double *b,const double *ml,const double *mr) const {
        int l=0,r=0;
        for (int i=0;i<n;++i) {
            const double ql=left[i]==i ? ml[l++] : q[left[i]];
            const double qr=right[i]==i ? mr[r++] : q[right[i]];
            const double a=0.75*(q[i]-ql);
            const double c=0.75*(qr-q[i]);
            const double pos=(std::max)(0.,(std::min)((std::min)(a,c),b[i]));
            const double neg=(std::min)(0.,(std::max)((std::max)(a,c),b[i]));
            b[i]=dg[i] ? pos+neg : 0.;
        }
    }

    void diffusion(const double *q,const double *b,const double *gl,const double *gr,
                   double *outL,double *outR) const {
        for (int i=0;i<n;++i) {
            const int j=right[i];
            if (j==i) { flux[i]=0.; moment[i]=0.; continue; }
            const double jump=((q[i]-q[j])+b[i])+b[j];
            const double f=trans[i]*jump-both[i]*(b[i]+b[j]);
            flux[i]=f;
            moment[i]=both[i]*jump-f;
        }
        // Preserve MATLAB's order: outgoing, incoming for dq; incoming,
        // outgoing for db. This also handles the periodic last-to-first face.
        for (int i=0;i<n;++i) {
            const int l=left[i];
            double d=right[i]==i ? 0. : -flux[i];
            double e=-4.*b[i];
            if (l!=i) { d=d+flux[l]; e=e+moment[l]; }
            if (right[i]!=i) e=e+moment[i];
            dq[i]=d;
            db[i]=e;
        }
        for (int t=0;t<nb;++t) {
            const int i=L[t];
            const double jump=(q[i]-gl[t])-b[i];
            const double f=(2.+(sigma-2.)*double(dg[i]))*jump+2.*b[i];
            dq[i]=dq[i]-f;
            db[i]=db[i]-(2.*jump-f);
            if (outL) outL[t]=f;
        }
        for (int t=0;t<nb;++t) {
            const int i=R[t];
            const double jump=(q[i]-gr[t])+b[i];
            const double f=(2.+(sigma-2.)*double(dg[i]))*jump-2.*b[i];
            dq[i]=dq[i]-f;
            db[i]=db[i]+(2.*jump-f);
            if (outR) outR[t]=f;
        }
        for (int i=0;i<n;++i) if (!dg[i]) db[i]=0.;
    }
};

// These reductions are diagnostics only. Apply MATLAB sum to all boundary
// vectors in one call, then replay net's scalar updates in substep order.
double reduce_net(mxArray *terms,int M,double mu) {
    if (!terms) return 0.;
    mxArray *inputs[2]={terms,mxCreateDoubleScalar(1.)};
    mxArray *sums=nullptr;
    if (mexCallMATLAB(1,&sums,2,inputs,"sum")!=0)
        mexErrMsgIdAndTxt(id,"Boundary reduction failed.");
    const double *s=mxGetPr(sums);
    double net=0.;
    for (int k=0;k<M;++k) {
        net=(net+s[4*k])-s[4*k+1];
        const double external=-s[4*k+2]-s[4*k+3];
        net=net+mu*external;
    }
    mxDestroyArray(sums);
    mxDestroyArray(inputs[1]);
    mxDestroyArray(terms);
    return net;
}
} // namespace

void mexFunction(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[]) {
    if (nrhs!=15 || nlhs!=6)
        mexErrMsgIdAndTxt(id,"weak20_mex requires 15 inputs and 6 outputs.");
    const mwSize size=mxGetNumberOfElements(prhs[0]);
    if (!size || size>INT_MAX/16) mexErrMsgIdAndTxt(id,"Invalid patch size.");
    const int n=int(size);
    const double *q0=matrix(prhs[0],n,1,"q"),*b0=matrix(prhs[1],n,1,"b");
    const mxLogical *dg=mask(prhs[2],n,"dg"),*stage2=mask(prhs[5],n,"stage2");
    const double *left1=matrix(prhs[3],n,1,"left"),*right1=matrix(prhs[4],n,1,"right");
    const double c=scalar(prhs[10],"c"),mu=scalar(prhs[11],"mu");
    const double h=scalar(prhs[12],"h"),sigma=scalar(prhs[13],"sigma");
    const double steps=scalar(prhs[14],"M");
    if (!(c>0. && c<=.30 && mu>=0. && mu<.005 && h>0. &&
          steps>=1. && steps<=INT_MAX/4 && steps==std::floor(steps)))
        mexErrMsgIdAndTxt(id,"Invalid small-mu patch parameters.");
    const int M=int(steps);
    int *left=static_cast<int *>(mxMalloc(4*size*sizeof(int)));
    int *right=left+n,*L=right+n,*R=L+n;
    int nb=0,nr=0;
    for (int i=0;i<n;++i) {
        const double l=left1[i],r=right1[i];
        if (!(l>=1 && l<=n && l==int(l) && r>=1 && r<=n && r==int(r)))
            mexErrMsgIdAndTxt(id,"Invalid neighbor at patch row %d.",i+1);
        left[i]=int(l)-1; right[i]=int(r)-1;
        if (left[i]==i) L[nb++]=i;
        if (right[i]==i) R[nr++]=i;
    }
    if (nb!=nr) mexErrMsgIdAndTxt(id,"Inconsistent patch endpoints.");
    const double *gL=matrix(prhs[6],nb,M+1,"gL"),*gR=matrix(prhs[7],nb,M+1,"gR");
    const double *mL=matrix(prhs[8],nb,M+1,"mL"),*mR=matrix(prhs[9],nb,M+1,"mR");
    if (!nb) { gL=gR=mL=mR=q0; } // Empty endpoint arrays on a full ring.
    plhs[0]=mxCreateDoubleMatrix(n,1,mxREAL);
    plhs[1]=mxCreateDoubleMatrix(n,1,mxREAL);
    plhs[2]=mxCreateDoubleMatrix(n,5,mxREAL);
    double *q=mxGetPr(plhs[0]),*b=mxGetPr(plhs[1]),*budget=mxGetPr(plhs[2]);
    double *buf=static_cast<double *>(mxMalloc(12*size*sizeof(double)));
    double *x=buf,*y=x+n,*f0=y+n,*f1=f0+n,*in0=f1+n,*in1=in0+n;
    double *trans=in1+n,*both=trans+n,*flux=both+n,*moment=flux+n,*dq=moment+n,*db=dq+n;
    Patch patch={n,nb,left,right,L,R,dg,sigma,trans,both,flux,moment,dq,db};
    for (int i=0;i<n;++i) {
        const int j=right[i];
        if ((j!=i && left[j]!=i) || (left[i]!=i && right[left[i]]!=i) ||
            bool(stage2[i])!=(dg[i] && dg[j]))
            mexErrMsgIdAndTxt(id,"Inconsistent patch face at row %d.",i+1);
        both[i]=(dg[i] && dg[j]) ? 1. : 0.;
        trans[i]=both[i] ? sigma : (dg[i]!=dg[j] ? 2. : 1.);
        q[i]=q0[i]; b[i]=dg[i] ? b0[i] : 0.;
    }
    mxArray *terms=nb ? mxCreateDoubleMatrix(nb,4*M,mxREAL) : nullptr;
    double *boundary=terms ? mxGetPr(terms) : buf;
    const double c3=3.*c,ch=.5*c,mu3=3.*mu;
    double maxRes=0.;
    int maxIt=0;
    for (int k=0;k<M;++k) {
        const mwSize off=mwSize(k)*nb;
        double *edge=boundary+4*off;
        patch.limit(q,b,mL+off,mR+off);
        for (int i=0;i<n;++i) f0[i]=q[i]+b[i];
        for (int i=0;i<n;++i) in0[i]=f0[left[i]];
        for (int t=0;t<nb;++t) in0[L[t]]=gL[off+t];
        for (int i=0;i<n;++i) {
            x[i]=q[i]+c*(in0[i]-f0[i]);
            y[i]=dg[i] ? b[i]+c3*((2.*q[i]-in0[i])-f0[i]) : 0.;
        }
        patch.limit(x,y,mL+off+nb,mR+off+nb);
        for (int i=0;i<n;++i) f1[i]=stage2[i] ? x[i]+y[i] : f0[i];
        for (int i=0;i<n;++i) in1[i]=f1[left[i]];
        for (int t=0;t<nb;++t) {
            const int i=L[t];
            in1[i]=dg[i] ? gL[off+nb+t] : in0[i];
        }
        for (int i=0;i<n;++i) {
            const double incoming=ch*(in0[i]+in1[i]);
            const double outgoing=ch*(f0[i]+f1[i]);
            budget[i]=budget[i]+incoming;
            budget[n+i]=budget[n+i]+outgoing;
            b[i]=.5*((b[i]+y[i])+c3*((2.*x[i]-in1[i])-f1[i]));
            q[i]=dg[i] ? q[i]+(incoming-outgoing) : x[i];
        }
        for (int t=0;t<nb;++t) {
            edge[t]=ch*(in0[L[t]]+in1[L[t]]);
            edge[nb+t]=ch*(f0[R[t]]+f1[R[t]]);
        }
        patch.limit(q,b,mL+off+nb,mR+off+nb);
        const double *gl=gL+off+nb,*gr=gR+off+nb;
        std::memcpy(x,q,size*sizeof(double));
        std::memcpy(y,b,size*sizeof(double));
        int it=1;
        for (;it<=80;++it) {
            patch.diffusion(x,y,gl,gr,nullptr,nullptr);
            double change=0.;
            for (int i=0;i<n;++i) {
                const double xn=q[i]+mu*dq[i],yn=b[i]+mu3*db[i];
                change=(std::max)(change,std::abs(xn-x[i]));
                change=(std::max)(change,std::abs(yn-y[i]));
                x[i]=xn; y[i]=yn;
            }
            if (it>=2 && change<=5e-16) break;
        }
        if (it>80) mexErrMsgIdAndTxt(id,"Diffusion iteration failed at substep %d, mu=%g.",k+1,mu);
        maxIt=(std::max)(maxIt,it);
        patch.diffusion(x,y,gl,gr,edge+2*nb,edge+3*nb);
        for (int i=0;i<n;++i) {
            const double delta=x[i]-q[i];
            maxRes=(std::max)(maxRes,std::abs(delta-mu*dq[i]));
            maxRes=(std::max)(maxRes,std::abs((y[i]-b[i])-mu3*db[i]));
            budget[2*n+i]=budget[2*n+i]+delta;
            const int j=right[i];
            if (j!=i) {
                const double load=mu*flux[i];
                budget[3*n+i]=budget[3*n+i]+load;
                budget[4*n+j]=budget[4*n+j]+load;
            }
            q[i]=x[i]; b[i]=y[i];
        }
    }
    patch.limit(q,b,mL+mwSize(M)*nb,mR+mwSize(M)*nb);
    const double net=reduce_net(terms,M,mu);
    plhs[3]=mxCreateDoubleScalar(net);
    plhs[4]=mxCreateDoubleScalar(maxRes);
    plhs[5]=mxCreateDoubleScalar(double(maxIt));
    mxFree(buf);
    mxFree(left);
}

#if defined(_MSC_VER)
#pragma float_control(pop)
#endif
