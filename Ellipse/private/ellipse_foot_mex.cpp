// Centred 20-site nu=4 rows on the ellipse. All arithmetic is double here.
// High-precision precomputed rows and diffusion solves stay with Advanpix.
#include "mex.h"
#include <cmath>
#include <algorithm>
#include <cfloat>
#include <cstddef>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace {
inline const double *arr(const mxArray *a, size_t n) {
    if (!a || !mxIsDouble(a)||mxIsSparse(a)||mxIsComplex(a)||mxGetNumberOfElements(a)!=n)
        mexErrMsgIdAndTxt("Ellipse:Input","Invalid size or numeric type.");
    return mxGetDoubles(a);
}
struct Series {
    double c[11], h[11];
    Series() {
        double H[15]={0},fac[15]={1};
        for(int j=1;j<=14;++j) {H[j]=H[j-1]+1.0/j;fac[j]=fac[j-1]*j;}
        for(int j=0;j<=10;j++) {
            c[j]=24/(fac[j]*fac[j+4]);
            h[j]=c[j]*(H[j]+H[j+4]-2*.57721566490153286);
        }
    }
    inline double eval(double r2) const {
        double y=(.025*.025)*r2,a=c[10],b=h[10];
        for(int i=9;i>=0;--i){a=a*y+c[i]; b=b*y+h[i];}
        const double x=r2/64, xx=x*x;
        return xx*xx*(b-std::log(std::max(DBL_MIN,y))*a);
    }
};
template<int K> inline void product(const double *A,const double *x,double *y) {
    for(int i=0;i<20;++i)y[i]=A[i]*x[0];
    for(int j=1;j<K;++j) for(int i=0;i<20;++i) y[i]+=A[i+20*j]*x[j];
}
}
void mexFunction(int nl,mxArray *out[],int nr,const mxArray *in[]){
    if(nr!=6||nl!=3||!mxIsStruct(in[1])||mxGetNumberOfElements(in[1])!=1)
        mexErrMsgIdAndTxt("Ellipse:Input","Use [u,norm1,valid]=ellipse_foot_mex(q,R,donor,t,n,a).");
    const size_t N=mxGetNumberOfElements(in[0]),m=mxGetNumberOfElements(in[2]);
    const double *q=arr(in[0],N),*ids=arr(in[2],m),*t=arr(in[3],m),*n=arr(in[4],m);
    const double off=arr(in[5],1)[0];
    if(N<20||N>10000000||m>N||(off!=-9&&off!=-10))
        mexErrMsgIdAndTxt("Ellipse:Size","Invalid stencil.");
    auto get=[&](const char*key,size_t count){return arr(mxGetField(in[1],0,key),count);};
    if(get("nu",1)[0]!=4) mexErrMsgIdAndTxt("Ellipse:nu","Expected nu=4.");
    const double *rows=get("row",480*N),*T=get("t",20*N),*Y=get("n",20*N);
    const double *F=get("F",220*N),*P=get("P",80*N),*G=get("G",80*N),*f=get("f",N),*g=get("g",N);
    for(size_t i=0;i<m;++i) if(!(ids[i]>=1&&ids[i]<=N&&ids[i]==std::floor(ids[i])))
        mexErrMsgIdAndTxt("Ellipse:Donor","Invalid donor index.");
    out[0]=mxCreateDoubleMatrix(m,1,mxREAL);out[1]=mxCreateDoubleMatrix(1,1,mxREAL);out[2]=mxCreateLogicalMatrix(m,1);
    double *u=mxGetDoubles(out[0]);mxLogical *ok=mxGetLogicals(out[2]);
    const double nan=mxGetNaN(); const Series coef; double peaks[4]={0,0,0,0};
    #ifdef _OPENMP
    #pragma omp parallel num_threads(4) if(m>=512)
    #endif
    {
        int thread=0;
        #ifdef _OPENMP
        thread=omp_get_thread_num();
        #endif
        double peak=0;
        #ifdef _OPENMP
        #pragma omp for schedule(static)
        #endif
        for(int i=0;i<(int)m;++i){
            const int p=int(ids[i])-1;
            const double x=t[i],y=n[i],r=x*x+y*y,v=x/7,rem=y-f[p]*(x*x);
            const double B[11]={rem-f[p]*g[p]*(x*x*x),y*y,x*rem,r*y,x*(y*y),r*r,r*r*y,r*x*y,r*(y*y),y*(x*x),y*y*y};
            double K[24],w[20];
            product<11>(F+220*p,B,K);
            for(int j=0;j<20;++j){
                double a=T[20*p+j]-x,b=Y[20*p+j]-y;
                K[j]+=coef.eval(a*a+b*b);
            }
            K[20]=1;K[21]=v;K[22]=v*v;K[23]=v*v*v;
            product<24>(rows+480*p,K,w);
            double e[4];
            for(int j=0;j<4;++j){
                double sum=0;
                for(int k=0;k<20;++k)sum+=P[80*p+20*j+k]*w[k];
                e[j]=K[20+j]-sum;
            }
            double sw=0,diff=0;
            for(int k=0;k<20;++k){
                const double *z=G+80*p+4*k;
                double a=w[k]+(z[0]*e[0]+z[1]*e[1]+z[2]*e[2]+z[3]*e[3]);
                int j=p+int(off)+k;
                if(j<0)j+=int(N);else if(j>=int(N))j-=int(N);
                sw+=std::abs(a);
                diff+=a*(q[j]-q[p]);
            }
            u[i]=q[p]+diff; ok[i]=std::isfinite(u[i])&&sw>0&&sw<10;
            if(ok[i])peak=std::max(peak,sw);else u[i]=nan;
        }
        peaks[thread]=peak;
    }
    *mxGetDoubles(out[1])=*std::max_element(peaks,peaks+4);
}
