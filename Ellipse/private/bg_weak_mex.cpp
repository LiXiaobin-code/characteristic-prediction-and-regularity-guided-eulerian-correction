// Burgers P1-DG / P0-FV on nonuniform chords. Iterative BE branch only.
// [q,b,budget,net,maxRes,maxIt,cfl]=bg_weak_mex(q,b,dg,left,right,stage2,
//                                     gL,gR,mL,mR,c,lambda,h,sigma,M,dt,cfl)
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
const char *const id="Burgers:weak";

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

inline double rusanov(double l,double r) {
    return (l*l+r*r)/4.-.5*(std::max)(std::abs(l),std::abs(r))*(r-l);
}

struct Patch {
    int n,nb;
    int *left,*right,*L,*R;
    const mxLogical *dg;
    double sigma;
    const double *h;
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
            const double f=trans[i]*jump-both[i]*(b[i]/h[i]+b[j]/h[j]);
            flux[i]=f;
            moment[i]=both[i]*jump;
        }
        // Match MATLAB db(i) update first, db(j) second, including at the seam.
        for (int i=0;i<n;++i) {
            const int l=left[i];
            double d=0.,e=-4.*b[i]/h[i];
            if (right[i]!=i) { d=-flux[i]; e=(e+moment[i]/h[i])-flux[i]; }
            if (l!=i) { d=d+flux[l]; e=(e+moment[l]/h[i])-flux[l]; }
            dq[i]=d;
            db[i]=e;
        }
        for (int t=0;t<nb;++t) {
            const int i=L[t];
            const double jump=(q[i]-gl[t])-b[i];
            const double f=((2.+(sigma-2.)*double(dg[i]))*jump+2.*b[i])/h[i];
            dq[i]=dq[i]-f;
            db[i]=db[i]-(2.*jump/h[i]-f);
            if (outL) outL[t]=f;
        }
        for (int t=0;t<nb;++t) {
            const int i=R[t];
            const double jump=(q[i]-gr[t])+b[i];
            const double f=((2.+(sigma-2.)*double(dg[i]))*jump-2.*b[i])/h[i];
            dq[i]=dq[i]-f;
            db[i]=db[i]+(2.*jump/h[i]-f);
            if (outR) outR[t]=f;
        }
        for (int i=0;i<n;++i) if (!dg[i]) db[i]=0.;
    }
};

// These reductions are diagnostics only. Apply MATLAB sum to all boundary
// vectors in one call, then replay net's scalar updates in substep order.
double reduce_net(mxArray *terms,int M,double lambda) {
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
        net=net+lambda*external;
    }
    mxDestroyArray(sums);
    mxDestroyArray(inputs[1]);
    mxDestroyArray(terms);
    return net;
}
} // namespace

void mexFunction(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[]) {
    if (nrhs!=17 || nlhs!=7)
        mexErrMsgIdAndTxt(id,"bg_weak_mex requires 17 inputs and 7 outputs.");
    const mwSize size=mxGetNumberOfElements(prhs[0]);
    if (!size || size>INT_MAX/16) mexErrMsgIdAndTxt(id,"Invalid patch size.");
    const int n=int(size);
    const double *q0=matrix(prhs[0],n,1,"q"),*b0=matrix(prhs[1],n,1,"b");
    const mxLogical *dg=mask(prhs[2],n,"dg"),*stage2=mask(prhs[5],n,"stage2");
    const double *left1=matrix(prhs[3],n,1,"left"),*right1=matrix(prhs[4],n,1,"right");
    const double *c=matrix(prhs[10],n,1,"c"),*h=matrix(prhs[12],n,1,"h");
    const double lambda=scalar(prhs[11],"lambda"),sigma=scalar(prhs[13],"sigma");
    const double steps=scalar(prhs[14],"M"),dt=scalar(prhs[15],"dt");
    double cfl=scalar(prhs[16],"cfl");
    if (!(lambda>=0. && dt>0. &&
          steps>=1. && steps<=INT_MAX/4 && steps==std::floor(steps)))
        mexErrMsgIdAndTxt(id,"Invalid small-lambda patch parameters.");
    const int M=int(steps);
    int *left=static_cast<int *>(mxMalloc(4*size*sizeof(int)));
    int *right=left+n,*L=right+n,*R=L+n;
    int nb=0,nr=0;
    for (int i=0;i<n;++i) {
        const double l=left1[i],r=right1[i];
        if (!(h[i]>0. && c[i]>0. && l>=1 && l<=n && l==int(l) && r>=1 && r<=n && r==int(r)))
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
    Patch patch={n,nb,left,right,L,R,dg,sigma,h,trans,both,flux,moment,dq,db};
    for (int i=0;i<n;++i) {
        const int j=right[i];
        if ((j!=i && left[j]!=i) || (left[i]!=i && right[left[i]]!=i) ||
            bool(stage2[i])!=(dg[i] && dg[j]))
            mexErrMsgIdAndTxt(id,"Inconsistent patch face at row %d.",i+1);
        both[i]=(dg[i] && dg[j]) ? 1. : 0.;
        const double base=2./(h[i]+h[j]);
        trans[i]=both[i] ? sigma*base : (dg[i]!=dg[j] ? 2./(dg[i]?h[j]:h[i]) : base);
        q[i]=q0[i]; b[i]=dg[i] ? b0[i] : 0.;
    }
    mxArray *terms=nb ? mxCreateDoubleMatrix(nb,4*M,mxREAL) : nullptr;
    double *boundary=terms ? mxGetPr(terms) : buf;
    const double ch=.5*dt,lambda3=3.*lambda;
    double maxRes=0.;
    int maxIt=0;
    for (int k=0;k<M;++k) {
        const mwSize off=mwSize(k)*nb;
        double *edge=boundary+4*off;
        patch.limit(q,b,mL+off,mR+off);
        int r=0;
        for (int i=0;i<n;++i) {
            cfl=(std::max)(cfl,c[i]*(std::abs(q[i])+std::abs(b[i])));
            const int j=right[i];
            const double neighbor=j==i ? gR[off+r++] : q[j]-b[j];
            f0[i]=rusanov(q[i]+b[i],neighbor);
        }
        for (int i=0;i<n;++i) in0[i]=f0[left[i]];
        for (int t=0;t<nb;++t) {
            const int i=L[t];
            in0[i]=rusanov(gL[off+t],q[i]-b[i]);
        }
        for (int i=0;i<n;++i) {
            x[i]=q[i]+c[i]*(in0[i]-f0[i]);
            y[i]=dg[i] ? b[i]+3.*c[i]*(((q[i]*q[i]+b[i]*b[i]/3.)-in0[i])-f0[i]) : 0.;
        }
        patch.limit(x,y,mL+off+nb,mR+off+nb);
        r=0;
        for (int i=0;i<n;++i) {
            cfl=(std::max)(cfl,c[i]*(std::abs(x[i])+std::abs(y[i])));
            const int j=right[i];
            const double neighbor=j==i ? gR[off+nb+r++] : x[j]-y[j];
            f1[i]=stage2[i] ? rusanov(x[i]+y[i],neighbor) : f0[i];
        }
        if (!(cfl<=.30+10.*mxGetEps()))
            mexErrMsgIdAndTxt(id,"CFL=%g at substep %d/%d.",cfl,k+1,M);
        for (int i=0;i<n;++i) in1[i]=f1[left[i]];
        for (int t=0;t<nb;++t) {
            const int i=L[t];
            in1[i]=dg[i] ? rusanov(gL[off+nb+t],x[i]-y[i]) : in0[i];
        }
        for (int i=0;i<n;++i) {
            const double incoming=ch*(in0[i]+in1[i]);
            const double outgoing=ch*(f0[i]+f1[i]);
            budget[i]=budget[i]+incoming;
            budget[n+i]=budget[n+i]+outgoing;
            b[i]=.5*((b[i]+y[i])+3.*c[i]*(((x[i]*x[i]+y[i]*y[i]/3.)-in1[i])-f1[i]));
            q[i]=dg[i] ? q[i]+(incoming-outgoing)/h[i] : x[i];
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
                const double xn=q[i]+lambda*dq[i]/h[i],yn=b[i]+lambda3*db[i]/h[i];
                change=(std::max)(change,std::abs(xn-x[i]));
                change=(std::max)(change,std::abs(yn-y[i]));
                x[i]=xn; y[i]=yn;
            }
            if (it>=2 && change<=5e-16) break;
        }
        if (it>80) mexErrMsgIdAndTxt(id,"Diffusion iteration failed at substep %d, lambda=%g.",k+1,lambda);
        maxIt=(std::max)(maxIt,it);
        patch.diffusion(x,y,gl,gr,edge+2*nb,edge+3*nb);
        for (int i=0;i<n;++i) {
            const double delta=x[i]-q[i];
            maxRes=(std::max)(maxRes,std::abs(delta-lambda*dq[i]/h[i]));
            maxRes=(std::max)(maxRes,std::abs((y[i]-b[i])-lambda3*db[i]/h[i]));
            budget[2*n+i]=budget[2*n+i]+h[i]*delta;
            const int j=right[i];
            if (j!=i) {
                const double load=lambda*flux[i];
                budget[3*n+i]=budget[3*n+i]+load;
                budget[4*n+j]=budget[4*n+j]+load;
            }
            q[i]=x[i]; b[i]=y[i];
        }
    }
    patch.limit(q,b,mL+mwSize(M)*nb,mR+mwSize(M)*nb);
    const double net=reduce_net(terms,M,lambda);
    plhs[3]=mxCreateDoubleScalar(net);
    plhs[4]=mxCreateDoubleScalar(maxRes);
    plhs[5]=mxCreateDoubleScalar(double(maxIt));
    plhs[6]=mxCreateDoubleScalar(cfl);
    mxFree(buf);
    mxFree(left);
}

#if defined(_MSC_VER)
#pragma float_control(pop)
#endif
