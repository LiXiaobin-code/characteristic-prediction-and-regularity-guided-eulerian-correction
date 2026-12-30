// Batched equivalent of cell_support.m. MATLAB orders pairs by distance then vertex.
#include "mex.h"
#include <algorithm>
#include <vector>
#include <cmath>
#include <utility>
#include <climits>
#include <omp.h>
static const double* matrix(const mxArray* a,mwSize m,mwSize n) {
 if(!mxIsDouble(a)||mxIsComplex(a)||mxIsSparse(a)||mxGetM(a)!=m||mxGetN(a)!=n)
   mexErrMsgIdAndTxt("support:array","Expected a full real matrix with the specified size.");
 return mxGetDoubles(a);
}
static inline double distance2(const double *p,int n,int a,const double z[3]){
 double x=p[a]-z[0], y=p[a+n]-z[1], t=p[a+2*n]-z[2];
 return (x*x+y*y)+t*t;
}
void mexFunction(int nlhs,mxArray **plhs,int nrhs,const mxArray **in){
 if(nlhs!=2||nrhs!=7) mexErrMsgIdAndTxt("support:usage","[J,k]=support_batch(p,t,center,nb,rad,strong,ids)");
 const mwSize nn=mxGetM(in[0]), mm=mxGetM(in[1]), nr=mxGetM(in[6]);
 if(nn>INT_MAX/3||mm>INT_MAX/3||nr>mm||!mxIsLogical(in[5])||mxIsSparse(in[5])||mxGetNumberOfElements(in[5])!=mm)
   mexErrMsgIdAndTxt("support:mask","Invalid mesh or strong mask.");
 int N=int(nn),M=int(mm),R=int(nr);
 auto p=matrix(in[0],N,3), t=matrix(in[1],M,3), center=matrix(in[2],M,3), nb=matrix(in[3],M,3),rad=matrix(in[4],M,1),ids=matrix(in[6],R,1);
 const mxLogical *strong=mxGetLogicals(in[5]);
 plhs[0]=mxCreateDoubleMatrix(R,20,mxREAL);plhs[1]=mxCreateDoubleMatrix(R,1,mxREAL);
 auto J=mxGetDoubles(plhs[0]);auto widths=mxGetDoubles(plhs[1]);
 if(R==0)return;
 int errors=0;
 int threads=std::min(6,std::max(1,R/1000));
 #pragma omp parallel num_threads(threads) reduction(+:errors)
 {
    std::vector<int> mark(M,-1),taken(N,-1),list;
    std::vector<std::pair<double,int>> candidates;
    list.reserve(128);candidates.reserve(128);
    #pragma omp for schedule(static)
    for(int row=0;row<R;++row){
        if(!(ids[row]>=1 && ids[row]<=M && std::floor(ids[row])==ids[row])){ ++errors;continue; }
        int i=int(ids[row])-1;
        double z[3]={center[i],center[i+M],center[i+2*M]};
        double radius=1.5*rad[i],lim=radius*radius;
        list.clear();list.push_back(i);mark[i]=row;candidates.clear();
        for(size_t k=0;k<list.size();++k){
            int q=list[k];
            for(int axis=0;axis<3;++axis){
                int col=q+axis*M;
                if(!(nb[col]>=0&&nb[col]<=M&&t[col]>=1&&t[col]<=N)){++errors;continue;}
                int r=int(nb[col])-1;
                if(r>=0&&strong[r]&&mark[r]!=row){
                    mark[r]=row;
                    if(distance2(center,M,r,z)<=lim) list.push_back(r);
                }
                int v=int(t[col])-1;
                if(taken[v]==row) continue;
                taken[v]=row;
                double d=distance2(p,N,v,z);
                if(d<=lim)candidates.emplace_back(d,v);
            }
        }
        int m=std::min(int(candidates.size()),20);
        std::partial_sort(candidates.begin(),candidates.begin()+m,candidates.end());
        while(m>=10){
            double d=0.;
            for(int a=0;a<3;++a){
                double s=0;
                for(int b=0;b<m;++b)s+=p[candidates[b].second+a*N];
                double v=s/m-z[a];d+=v*v;
            }
            if(std::sqrt(d)<=.5*rad[i])break;
            --m;
        }
        widths[row]=m;
        for(int k=0;k<m;++k)J[row+k*R]=double(candidates[k].second+1);
    }
 }
 if(errors)mexErrMsgIdAndTxt("support:index","Invalid triangle or vertex index.");
}
