// Geometry-only Matérn spline evaluation and independent small dense solves.
#include "mex.h"
#include "lapack.h"
#include <cmath>
#include <cstring>
#include <algorithm>
#include <omp.h>
void mexFunction(int nl,mxArray *out[],int nr,const mxArray *in[]){
    if(nl!=1 || (nr!=2 && nr!=3 && nr!=4)) mexErrMsgTxt("Expected A,R or Z,coeff,k[,P]");
    for(int j=0;j<nr;j++)
        if(!mxIsDouble(in[j])||mxIsComplex(in[j])||mxIsSparse(in[j])) mexErrMsgTxt("Full real double required");
    const double *x=mxGetPr(in[0]), *s=mxGetPr(in[1]);
    if(nr>=3){
        if(mxGetNumberOfElements(in[2])!=1) mexErrMsgTxt("k must be scalar.");
        const int k=int(mxGetScalar(in[2])), m=int(mxGetM(in[0])), L=int(mxGetM(in[1]));
        if(k<10 || k>20 || (m!=k+1 && m!=k+6) || mxGetN(in[1])!=4 || L!=24576 ||
           mxGetNumberOfElements(in[0])%(3*m)) mexErrMsgTxt("Unexpected spline input.");
        const int n=int(mxGetNumberOfElements(in[0])/(3*m));
        if(nr==4){
            // Same polynomial columns as MATLAB. Solve each independent augmented
            // system in private storage. If either classification might be near
            // a threshold, the caller evaluates the whole batch by the original path.
            if(k!=20 || mxGetNumberOfElements(in[3])!=size_t(n)*m*10) mexErrMsgTxt("Bad polynomial columns");
            const double *poly=mxGetPr(in[3]);
            const ptrdiff_t dim=30,nrhs=m-k;
            const mwSize dims[]={mwSize(k),mwSize(nrhs),mwSize(n)};
            out[0]=mxCreateNumericArray(3,dims,mxDOUBLE_CLASS,mxREAL);
            double *result=mxGetPr(out[0]);
            int uncertain=0;
            #pragma omp parallel for num_threads(10) schedule(static) reduction(+:uncertain)
            for(int b=0;b<n;b++){
                const double *z=x+b*3*m,*p=poly+b*10*m;
                double a[900]={},lu[900],r[180],sol[180];
                ptrdiff_t ip[30],info=0;
                bool bad=false;
                for(int j=0;j<m;j++){
                    for(int i=0;i<k && i<=j;i++){
                        double x0=z[i]-z[j], x1=z[m+i]-z[m+j], x2=z[2*m+i]-z[2*m+j];
                        double d=18*std::sqrt((x0*x0+x1*x1)+x2*x2);
                        if(!(d<=12)){bad=true;continue;}
                        int l=std::min(int(d*2048),L-1);
                        double h=d-l/2048.;
                        double y=((s[l]*h+s[l+L])*h+s[l+2*L])*h+s[l+3*L];
                        if(j<k)a[i+30*j]=a[j+30*i]=y;
                        else r[i+30*(j-k)]=y;
                    }
                    for(int l=0;l<10;l++){
                        if(j<k)a[20+l+30*j]=a[j+30*(20+l)]=p[j+m*l];
                        else r[20+l+30*(j-k)]=p[j+m*l];
                    }
                }
                if(bad){++uncertain;continue;}
                std::memcpy(lu,a,sizeof(a));
                std::memcpy(sol,r,nrhs*30*sizeof(double));
                dgesv(&dim,&nrhs,lu,&dim,ip,sol,&dim,&info);
                if(info){++uncertain;continue;}
                for(int c=0;c<nrhs;c++){
                    double *w=result+20*(b*nrhs+c);
                    const double *v=sol+30*c;
                    double norm=0,sum[30]={},absbound[30]={};
                    for(int i=0;i<20;i++){ w[i]=v[i];norm+=std::abs(v[i]); }
                    if(!(norm<10.-1e-10)){bad=true;break;}
                    for(int j=0;j<30;j++)for(int i=0;i<30;i++){
                        double y=a[i+j*30]*v[j];
                        sum[i]+=y;absbound[i]+=std::abs(y);
                    }
                    for(int i=0;i<30;i++){
                        double rhs=r[30*c+i];
                        // 2e-14 exceeds twice gamma_31 in double precision.
                        if(!(std::abs(sum[i]-rhs)+2e-14*(absbound[i]+std::abs(rhs))<1e-8))bad=true;
                    }
                }
                if(bad)++uncertain;
            }
            if(uncertain){mxDestroyArray(out[0]);out[0]=mxCreateDoubleMatrix(0,0,mxREAL);}
            return;
        }
        const mwSize dims[]={mwSize(k),mwSize(m),mwSize(n)};
        out[0]=mxCreateNumericArray(3,dims,mxDOUBLE_CLASS,mxREAL);
        double *result=mxGetPr(out[0]);
        int bad=0;
        #pragma omp parallel for num_threads(10) schedule(static) reduction(+:bad) if(n>=64)
        for(int b=0;b<n;b++){
            const double *z=x+b*3*m;
            double *K=result+b*k*m;
            for(int j=0;j<m;j++)for(int i=0;i<k && i<=j;i++){
                double x0=z[i]-z[j], x1=z[m+i]-z[m+j], x2=z[2*m+i]-z[2*m+j];
                double d=18*std::sqrt((x0*x0+x1*x1)+x2*x2);
                if(!(d<=12)){++bad;continue;}
                int l=std::min(int(d*2048),L-1);
                double h=d-l/2048.;
                double y=((s[l]*h+s[l+L])*h+s[l+2*L])*h+s[l+3*L];
                K[i+k*j]=y;
                if(j<k)K[j+k*i]=y;
            }
        }
        if(bad){mxDestroyArray(out[0]);out[0]=mxCreateDoubleMatrix(0,0,mxREAL);}
        return;
    }
    const ptrdiff_t m=mxGetM(in[0]);
    const int n=m?int(mxGetNumberOfElements(in[0])/(m*m)):0;
    if(m<20||m>30||!n||mxGetNumberOfElements(in[0])!=m*m*n||
       mxGetM(in[1])!=m||mxGetNumberOfElements(in[1])%(n*m)) mexErrMsgTxt("Bad batch size");
    const ptrdiff_t rhs=mxGetNumberOfElements(in[1])/(n*m);
    if(rhs!=1 && rhs!=6)mexErrMsgTxt("Bad RHS count");
    out[0]=mxDuplicateArray(in[1]);
    double *b=mxGetPr(out[0]);
    int bad=0;
    #pragma omp parallel for num_threads(10) schedule(static) reduction(+:bad) if(n>=64)
    for(int j=0;j<n;j++){
        double a[900]; ptrdiff_t ip[30],info=0;
        std::memcpy(a,x+j*m*m,sizeof(double)*m*m);
        dgesv(&m,&rhs,a,&m,ip,b+j*m*rhs,&m,&info);
        if(info!=0)++bad;
    }
    if(bad){mxDestroyArray(out[0]);out[0]=mxCreateDoubleMatrix(0,0,mxREAL);}
}
