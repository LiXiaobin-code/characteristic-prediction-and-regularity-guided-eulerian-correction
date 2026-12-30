// Optional accelerator for the 38 interior log norms. The estimator and PDE are MATLAB.
#include "mex.h"
#include <immintrin.h>
#include <unordered_map>
#include <vector>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <limits>
#include <omp.h>
namespace {
constexpr int K=40;
struct DD { double a,b; };
inline DD add(DD a, DD b){
    double s=a.a+b.a, v=s-a.a, e=(a.a-(s-v))+(b.a-v)+a.b+b.b;
    double t=s+e; return {t,e-(t-s)};
}
inline DD neg(DD x){return {-x.a,-x.b};}
inline DD mul(DD x, DD y){
    double z=x.a*y.a;
    double t=134217729.*x.a,p=t-(t-x.a),q=x.a-p;
    t=134217729.*y.a; double r=t-(t-y.a),s=y.a-r;
    double e=(((p*r-z)+p*s)+q*r)+q*s+x.a*y.b+x.b*y.a;
    double a=z+e;return {a,e-(a-z)};
}
inline DD divd(DD x, DD y){
    double a=x.a/y.a;
    DD r=add(x,neg(mul({a,0},y)));
    return add({a,0},{(r.a+r.b)/y.a,0});
}
struct Series{
    DD c[18]; double v,ratio; int integer,degree;
    void init(int order){
        integer=order%200==0 ? order/200:0;
        v=order/200.;
        degree=integer ? integer-1 : 17;
        ratio=integer ? (integer%2?-1.:1.)/std::tgamma(v) : std::tgamma(-v)/std::tgamma(v);
        c[0]={1,0};
        for(int j=1;j<=degree;++j)
            c[j]=divd(mul(c[j-1],{200.,0}),{double(j*(200*j-order)),0});
    }
    double extra(double x) const { double term=1.,total=1.;
        if(integer){
            double u=-1.1544313298030657212-std::log(x);
            for(int i=1;i<=integer;i++)u+=1./i;
            term=1./std::tgamma(v+1);total=u*term;
            for(int j=1;j<=15;++j){
                term*=x/(j*(j+v)); u+=1./j+1./(j+v); total+=term*u;
                if(term<1.e-28)break;
            }
        }else{
            for(int j=1;j<=15;++j){
                term*=x/(j*(j+v)); total+=term;
                if(term<1.e-28)break;
            }
        }
        return ratio*std::pow(x,v)*total;
    }
    DD eval(DD t)const{
        DD a=c[degree];
        for(int j=degree-1;j>=0;--j)a=add(c[j],mul(a,t));
        double x=t.a,term=1.,total=1.;
        if(integer){
            double u=-1.1544313298030657212-std::log(x);
            for(int i=1;i<=integer;i++)u+=1./i;
            term=1./std::tgamma(v+1);total=u*term;
            for(int j=1;j<=15;++j){
                term*=x/(j*(j+v)); u+=1./j+1./(j+v); total+=term*u;
                if(term<1.e-28)break;
            }
        }else{
            for(int j=1;j<=15;++j){
                term*=x/(j*(j+v)); total+=term;
                if(term<1.e-28)break;
            }
        }
        return add(a,{ratio*std::pow(x,v)*total,0});
    }
};

struct Row{ double L[820],anchor[40]; };
struct CacheItem {int id;unsigned long long hash; Row *row;};
static std::unordered_map<int,int> address;
static std::vector<CacheItem> pool;
static size_t pointer=0;
void release(){
    for(auto &s:pool)delete s.row;
    pool.clear();address.clear(); pointer=0;
}
unsigned long long keyOf(const double *x,double alpha){
    unsigned long long h=0xcbf29ce484222325ULL,t;
    for(int i=0;i<3*K;++i){std::memcpy(&t,x+i,8); h=(h^t)*1099511628211ULL;}
    std::memcpy(&t,&alpha,8);return (h^t)*1099511628211ULL;
}
bool build(const double* X,double alpha,const Series &a,Row& dest){
    DD L[K*K],y[K];DD scale=mul({.5*alpha,0},{.5*alpha,0});
    int id=0;
    for(int i=0;i<K;i++){
        DD z={1,0};
        for(int j=0;j<=i;j++){
            DD x={1.,0};
            if(j!=i){
                DD r={0,0};
                for(int b=0;b<3;b++){
                    DD h=add({X[b*K+i],0},{-X[b*K+j],0});
                    r=add(r,mul(h,h));
                }
                DD d=mul(r,scale);
                if(!(d.a>0&&d.a<.25))return false;
                x=a.eval(d);
            }
            for(int k=0;k<j;k++)x=add(x,neg(mul(L[i*K+k],L[j*K+k])));
            if(i==j){
                if(!(x.a>0.))return false;
                double h=std::sqrt(x.a); DD r=add(x,neg(mul({h,0},{h,0})));
                L[i*K+i]=add({h,0},{(r.a+r.b)/(2*h),0});
            }else{
                L[i*K+j]=divd(x,L[j*K+j]);
                z=add(z,neg(mul(L[i*K+j],y[j])));
            }
            dest.L[id++]=L[i*K+j].a;
        }
        y[i]=divd(z,L[i*K+i]);dest.anchor[i]=y[i].a;
    }
    return true;
}
// A vector lane stores one stencil. Dot products keep the original scalar order.
using V=__m256d;
struct D4{V a,b;};
static inline V plus4(V a,V b){return _mm256_add_pd(a,b);}
static inline V minus4(V a,V b){return _mm256_sub_pd(a,b);}
static inline V times4(V a,V b){return _mm256_mul_pd(a,b);}
static inline V zero4(){return _mm256_setzero_pd();}
static inline D4 expand4(double v){return {_mm256_set1_pd(v),zero4()};}
static inline D4 neg4(D4 v){return {minus4(zero4(),v.a),minus4(zero4(),v.b)};}
static inline D4 add4(D4 x,D4 y){
    V s=plus4(x.a,y.a), v=minus4(s,x.a);
    V e=plus4(plus4(plus4(minus4(x.a,minus4(s,v)),minus4(y.a,v)),x.b),y.b);
    V t=plus4(s,e);
    return {t,minus4(e,minus4(t,s))};
}
static inline D4 mul4(D4 x,D4 y){
    V z=times4(x.a,y.a);
    V e=plus4(plus4(_mm256_fmsub_pd(x.a,y.a,z),times4(x.a,y.b)),times4(x.b,y.a));
    V a=plus4(z,e);return {a,minus4(e,minus4(a,z))};
}
static inline D4 div4(D4 x,D4 y){
    D4 a={_mm256_div_pd(x.a,y.a),zero4()};
    D4 r=add4(x,neg4(mul4(a,y)));
    return add4(a,{_mm256_div_pd(plus4(r.a,r.b),y.a),zero4()});
}
static inline D4 sqrt4(D4 x){
    D4 h={_mm256_sqrt_pd(x.a),zero4()};
    D4 r=add4(x,neg4(mul4(h,h)));
    return add4(h,{_mm256_div_pd(plus4(r.a,r.b),plus4(h.a,h.a)),zero4()});
}
static bool build4(const double *const*X,double alpha,const Series &a, Row **dest){
    D4 L[820],y[K],P[3*K]; D4 scale=mul4(expand4(.5*alpha),expand4(.5*alpha));
    for(int j=0;j<3*K;++j)P[j]={_mm256_set_pd(X[3][j],X[2][j],X[1][j],X[0][j]),zero4()};
    int id=0; D4 c[18];
    for(int i=0;i<=a.degree;++i)c[i]={_mm256_set1_pd(a.c[i].a),_mm256_set1_pd(a.c[i].b)};
    for(int i=0;i<K;i++){
        D4 z=expand4(1);
        int p=i*(i+1)/2;
        for(int j=0;j<=i;j++){
            int q=j*(j+1)/2;
            D4 x=expand4(1);
            if(j!=i){
                D4 r=expand4(0);
                for(int b=0;b<3;b++){
                    D4 h=add4(P[b*K+i],neg4(P[b*K+j]));
                    r=add4(r,mul4(h,h));
                }
                D4 d=mul4(r,scale);
                if(_mm256_movemask_pd(_mm256_cmp_pd(d.a,zero4(),_CMP_GT_OQ))!=15||
                   _mm256_movemask_pd(_mm256_cmp_pd(d.a,_mm256_set1_pd(.25),_CMP_LT_OQ))!=15)return false;
                x=c[a.degree];
                for(int l=a.degree-1;l>=0;--l)x=add4(c[l],mul4(x,d));
                double b[4];_mm256_storeu_pd(b,d.a);
                for(int h=0;h<4;h++)b[h]=a.extra(b[h]);
                x=add4(x,{_mm256_loadu_pd(b),zero4()});
            }
            for(int k=0;k<j;k++)x=add4(x,neg4(mul4(L[p+k],L[q+k])));
            if(j==i){
                if(_mm256_movemask_pd(_mm256_cmp_pd(x.a,zero4(),_CMP_GT_OQ))!=15)return false;
                L[id]=sqrt4(x);
            }else{
                L[id]=div4(x,L[q+j]);
                z=add4(z,neg4(mul4(L[id],y[j])));
            }
            double tmp[4]; _mm256_storeu_pd(tmp,L[id].a);
            for(int k=0;k<4;k++)dest[k]->L[id]=tmp[k];
            ++id;
        }
        y[i]=div4(z,L[id-1]);double tmp[4]; _mm256_storeu_pd(tmp,y[i].a);
        for(int k=0;k<4;k++)dest[k]->anchor[i]=tmp[k];
    }
    return true;
}
inline double apply(const Row &c,const double *f){
    double y[K]={},ss=0;
    int pos=0;
    for(int i=0;i<K;++i){
        double z=f[i]-f[0];
        for(int j=0;j<i;++j)z-=c.L[pos++]*y[j];
        y[i]=z/c.L[pos++];
        double value=y[i]+c.anchor[i]*f[0];
        ss+=value*value;
    }
    return .5*std::log(std::max(ss,1.e-300));
}
}
void mexFunction(int nlhs,mxArray**out,int nrhs,const mxArray**in){
    if(!nrhs&&!nlhs){release();return;}
    if(nrhs!=7||nlhs<1||nlhs>2)mexErrMsgTxt("Expected X,F,alpha,ids,column,order200,capacity.");
    for(int k=0;k<7;k++)if(!mxIsDouble(in[k])||mxIsComplex(in[k])||mxIsSparse(in[k]))mexErrMsgTxt("Use full double.");
    const int n=int(mxGetN(in[1])),m=int(mxGetNumberOfElements(in[4])),cap=int(mxGetScalar(in[6]));
    if(n<1||m<1||mxGetM(in[1])!=K||mxGetNumberOfElements(in[0])!=size_t(n)*3*K||
       mxGetNumberOfElements(in[3])!=n||mxGetNumberOfElements(in[5])!=m||cap<2*m||cap>1250000)mexErrMsgTxt("Bad dimensions or cache size.");
    double alpha=mxGetScalar(in[2]);
    const double*X=mxGetDoubles(in[0]),*F=mxGetDoubles(in[1]),*I=mxGetDoubles(in[3]),*idx=mxGetDoubles(in[4]),*order=mxGetDoubles(in[5]);
    if(pool.empty())mexAtExit(release);
    out[0]=mxCreateDoubleMatrix(m,1,mxREAL);double*Y=mxGetDoubles(out[0]);
    std::vector<int> miss;std::vector<Row*> rows(m);
    std::vector<unsigned long long> hash(n);
    Series coeff[821];bool has[821]={};
    for(int i=0;i<n;++i)hash[i]=keyOf(X+3*K*i,alpha);
    // All pairs within one call are unique. Evaluate hits first to prevent overwriting active slots.
    for(int j=0;j<m;j++){
        if(!(idx[j]>=1&&idx[j]<=n&&order[j]>0&&order[j]<=820))mexErrMsgTxt("Bad curve coordinate.");
        int i=int(idx[j])-1,k=int(order[j]);
        if(!(I[i]>=1&&I[i]<=529464))mexErrMsgTxt("Unexpected mesh.");
        int key=1024*int(I[i])+k;
        auto it=address.find(key);
        if(it!=address.end()&&pool[it->second].hash==hash[i])rows[j]=pool[it->second].row;
        else{
            if(!has[k]){coeff[k].init(k);has[k]=true;}
            miss.push_back(j);rows[j]=nullptr;
        }
    }
    int threads=std::min(12,omp_get_max_threads());
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int j=0;j<m;++j)if(rows[j]) Y[j]=apply(*rows[j],F+K*(int(idx[j])-1));
    for(int j:miss){
        int i=int(idx[j])-1,key=1024*int(I[i])+int(order[j]);
        auto it=address.find(key);
        int slot;
        if(it!=address.end()){slot=it->second;pool[slot].hash=hash[i];}
        else if(pool.size()<size_t(cap)){
            slot=int(pool.size());pool.push_back({key,hash[i],new Row});address[key]=slot;
        }else{
            slot=int(pointer);pointer=(pointer+1)%pool.size();address.erase(pool[slot].id);
            pool[slot].id=key;pool[slot].hash=hash[i];address[key]=slot;
        }
        rows[j]=pool[slot].row;
    }
    int bad=0;
    #pragma omp parallel for schedule(static) num_threads(threads) reduction(+:bad)
    for(int r=0;r<int(miss.size());r+=4){
        int k=int(order[miss[r]]);
        if(r+3<int(miss.size()) && order[miss[r+1]]==k && order[miss[r+2]]==k && order[miss[r+3]]==k){
            const double*xx[4];Row*dst[4];
            for(int b=0;b<4;++b){int z=miss[r+b];xx[b]=X+3*K*(int(idx[z])-1);dst[b]=rows[z];}
            if(!build4(xx,alpha,coeff[k],dst))++bad;
            else for(int b=0;b<4;++b){int z=miss[r+b];Y[z]=apply(*dst[b],F+K*(int(idx[z])-1));}
        }else for(int u=r;u<std::min(r+4,int(miss.size()));++u){
        int j=miss[u],i=int(idx[j])-1;
        if(!build(X+3*K*i,alpha,coeff[int(order[j])],*rows[j]))++bad;
        else Y[j]=apply(*rows[j],F+K*i);
    }
    }
    if(bad){release();mexErrMsgTxt("Native norm factor failed.");}
    if(nlhs==2){out[1]=mxCreateDoubleMatrix(1,3,mxREAL);auto v=mxGetDoubles(out[1]);v[0]=m;v[1]=double(miss.size());v[2]=double(pool.size());}
}
