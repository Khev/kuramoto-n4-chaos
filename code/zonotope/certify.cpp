// Independent enclosure of the phase-difference return map.
// Build with the flags in run.sh. All endpoints are doubles. x86-64 SSE2.
#include <immintrin.h>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <cassert>
#include <omp.h>
using namespace std;
constexpr int P=12, STEPS=184;
constexpr double STEP=0.078125;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
#ifdef PADDED
constexpr unsigned MODE=_MM_ROUND_NEAREST;
inline __m128d outward(__m128d x){
    // Also verify with round-to-nearest, adding 1 ulp toward +infinity
    // to each upper endpoint (including negated lower endpoints).
    auto up=[](double z){return nextafter(z, numeric_limits<double>::infinity());};
    return _mm_set_pd(up(_mm_cvtsd_f64(_mm_unpackhi_pd(x,x))),up(_mm_cvtsd_f64(x)));
}
#else
constexpr unsigned MODE=_MM_ROUND_UP;
inline __m128d outward(__m128d x){return x;}
#endif
static void fpcheck(){
    unsigned flags=_mm_getcsr();
    assert((flags & (_MM_ROUND_MASK | 0x8040u)) == MODE);
    assert(!(flags & (_MM_EXCEPT_INVALID | _MM_EXCEPT_DIV_ZERO | _MM_EXCEPT_OVERFLOW)));
}
static void rounding(){
    _mm_setcsr((_mm_getcsr() & ~(_MM_ROUND_MASK | 0x8040u | 0x3fu)) | MODE);
    fpcheck();
}
struct I{
    __m128d v; // (-lower,upper)
    I() = default;
    explicit I(__m128d z):v(z){}
    I(double a):v(_mm_set_pd(a,-a)){}
    I(double a,double b):v(_mm_set_pd(b,-a)){}
    double lo() const{return -_mm_cvtsd_f64(v);}
    double hi() const{return _mm_cvtsd_f64(_mm_unpackhi_pd(v,v));}
    double mag()const{return max(-lo(),hi());}
    double mid()const{return (hi()+lo())*0.5;}
    bool good()const{return isfinite(lo()) && isfinite(hi()) && lo()<=hi();}
};
inline I operator+(I a,I b){return I(outward(_mm_add_pd(a.v,b.v)));}
inline I operator-(I a){return I(_mm_shuffle_pd(a.v,a.v,1));}
inline I operator-(I a,I b){return a+(-b);}
inline I posmul(I a,double b){return I(outward(_mm_mul_pd(a.v,_mm_set1_pd(b))));} // b>=0
inline I mulpt(I a,double b){return b>=0 ? posmul(a,b):posmul(-a,-b);}
inline I operator*(I a,I b){
    // For each endpoint of b compute (-min(a*b_i),max(a*b_i)).
    I x=mulpt(a,b.lo()),y=mulpt(a,b.hi());
    return I(_mm_max_pd(x.v,y.v));
}
inline I by(I a,double b){return I(outward(_mm_div_pd(a.v,_mm_set1_pd(b))));} // b>0
inline I recip(I b){assert(b.lo()>0);return I(outward(_mm_div_pd(_mm_set_pd(1,-1),_mm_set_pd(b.lo(),b.hi()))));}
inline I sym(double r){return I(-r,r);}
inline I radius(I a){return sym(a.mag());}
struct Chart{const char* name; I center[2],col[2][2],inv[2][2],width[2];};
#include "charts.inc"
I tau,k,w,inv[P+2],fac[24];
void initialize(){
    rounding();
    tau=posmul(halfPi,4); k=by(23,80); w=by(2,3);
    for(int j=1;j<=P+1;j++)inv[j]=by(1,j);
    fac[0]=1; for(int i=1;i<24;i++)fac[i]=by(fac[i-1],i);
    assert(w.lo()<w.hi() && (I(1)+I(0x1p-60)).hi()>1 && (I(-1)-I(0x1p-60)).lo()<-1);
}
// At m use degrees 21 and 20 with remainders <=1/22!,1/21!.
// Extend to the input interval with global Lipschitz constant one.
inline void trig(I a,I &s,I &c){
    double m=a.mid();
    int n=int(round(m/1.5707963267948966));
    I x=I(m)-mulpt(halfPi,n);
    assert(x.mag()<=1);
    I y=-(x*x);
    I u=fac[21],v=fac[20];
    for(int i=9;i>=0;i--){u=fac[2*i+1]+y*u; v=fac[2*i]+y*v;}
    u=x*u+sym(fac[22].hi()); v=v+sym(fac[21].hi());
    if(n%2)swap(u,v);
    if((n&2)!=0)u=-u;
    if(((n+1)&2)!=0)v=-v;
    I e=radius(a-I(m)); s=u+e; c=v+e;
}
using V=array<I,3>;
using S=array<I,6>;
using G=array<double,3>;
using M=array<V,3>; // columns
inline V operator+(V a,const V& b){for(int i=0;i<3;i++)a[i]=a[i]+b[i];return a;}
inline V operator-(V a,const V& b){for(int i=0;i<3;i++)a[i]=a[i]-b[i];return a;}
inline V operator*(V a,I b){for(auto& x:a)x=x*b;return a;}
inline V scale(V a,double b){for(auto& x:a)x=mulpt(x,b);return a;}
inline I dot(const V& a,const G& b){return mulpt(a[0],b[0])+mulpt(a[1],b[1])+mulpt(a[2],b[2]);}
inline S diff(const V& x){return {x[0],x[1],x[2],x[0]+x[1],x[1]+x[2],x[0]+x[1]+x[2]};}
inline V coupling(const S& s){
    I l=s[1]-s[5],r=s[4]-s[3];
    return V{l+r-posmul(s[0],2),s[0]+s[2]-s[3]-s[4]-posmul(s[1],2),l-r-posmul(s[2],2)}*k;
}
inline V field(V x){
    S a=diff(x),s; I tmp;
    for(int i=0;i<6;i++)trig(a[i],s[i],tmp);
    return coupling(s)+V{w,w,w};
}
// Normalized Taylor coefficients through degree L of the solution starting at x.
template<int L> V series(V x,V* q,S* c){
    S s[L],v[L];
    S a=diff(x);
    for(int i=0;i<6;i++)trig(a[i],s[0][i],c[0][i]);
    q[0]=x;
    for(int n=0;n<L;n++){
        if(n)for(int i=0;i<6;i++){
            I f=0,g=0;
            for(int j=0;j<n;j++){
                f=f+v[j][i]*c[n-1-j][i]; g=g+v[j][i]*s[n-1-j][i];
            }
            s[n][i]=f*inv[n]; c[n][i]=-g*inv[n];
        }
        V b=coupling(s[n]);
        if(!n)b=b+V{w,w,w};
        v[n]=diff(b);
        q[n+1]=b*inv[n+1];
    }
    return q[L];
}
// Derivative of the *finite Taylor polynomial* over the initial box.
M jacobian(V box,double h){
    V temp[P+1]; S c[P]; series<P>(box,temp,c);
    M J;
    for(int b=0;b<3;b++){
        V z[P+1]; S d[P];
        z[0]=V{0,0,0}; z[0][b]=1;
        for(int n=0;n<P;n++){
            d[n]=diff(z[n]); S ds;
            for(int i=0;i<6;i++){
                I v=0;
                for(int j=0;j<=n;j++)v=v+c[n-j][i]*d[j][i];
                ds[i]=v;
            }
            z[n+1]=coupling(ds)*inv[n+1];
        }
        V val=z[P]; for(int n=P-1;n>=0;n--)val=z[n]+scale(val,h);
        J[b]=val;
    }
    return J;
}
// Retain a zonotope, with new axis generators for width lost on each step.
// No orthogonality assumption or matrix inversions in propagation.
struct Bundle{
    G center;
    G gen[5+3*STEPS];
    int size=0;
    V point()const{return {center[0],center[1],center[2]};}
    V hull()const{
        V r{0,0,0};
        for(int j=0;j<size;j++)for(int i=0;i<3;i++)r[i]=r[i]+sym(abs(gen[j][i]));
        return point()+r;
    }
    void save(V v,G& g,V& err){
        for(int i=0;i<3;i++){
            g[i]=v[i].mid();
            err[i]=err[i]+radius(v[i]-I(g[i]));
        }
    }
    void addErrors(const V& err){
        for(int i=0;i<3;i++){
            assert(size<int(std::size(gen)));
            gen[size]={0,0,0}; gen[size++][i]=err[i].mag();
        }
    }
    void step(const V& box,double h){
        V q[P+2]; S c[P+1];
        // |f_i| < 2.4; two enclosure refinements by the integral equation.
        I dt(min(0.,h),max(0.,h));
        V tube=box+V{sym(2.5),sym(2.5),sym(2.5)}*dt;
        for(int j=0;j<2;j++)tube=box+field(tube)*dt;
        V rem=series<P+1>(tube,q,c);
        series<P>(point(),q,c);
        V val=q[P]+scale(rem,h);
        for(int n=P-1;n>=0;n--)val=q[n]+scale(val,h);
        M J=jacobian(box,h);
        V err{0,0,0};
        save(val,center,err);
        for(int j=0;j<size;j++){
            auto g=gen[j];
            save(scale(J[0],g[0])+scale(J[1],g[1])+scale(J[2],g[2]),gen[j],err);
        }
        addErrors(err);
    }
};
struct Cell{int src; double u,r,s,t;}; // source midpoint and radii
struct Output{I time, u[2], s[2], p[2];};
bool integrate(Cell a,Output& out){
    const Chart& A=charts[a.src]; Bundle B;
    V err{0,0,0};
    V x{A.center[0],0,A.center[1]};
    V e{A.col[0][0],0,A.col[0][1]},f{A.col[1][0],0,A.col[1][1]};
    B.save(x+scale(e,a.u)+scale(f,a.s),B.center,err);
    B.save(scale(e,a.r),B.gen[B.size++],err);
    B.save(scale(f,a.t),B.gen[B.size++],err);
    B.addErrors(err);
    I t=0; V box;
    for(int n=0;;n++){
        box=B.hull();
        for(auto v:box)if(!v.good() || v.mag()>32 || (v-I(v.mid())).mag()>0.18)return false;
        double gap=tau.mid()-B.center[1];
        if(abs(gap)<1e-8)break;
        if(n>=STEPS)return false;
        double h=gap>0.055 ? STEP : clamp(gap*1.5,-STEP,STEP);
        B.step(box,h); t=t+I(h);
    }
    // Any meeting with g=tau is the first return (all section speeds 2/3).
    // In |dt| <= 2*b, |g-tau| <= 6*b. Here |g'-2/3| <= K |g-tau|.
    double b=(box[1]-tau).mag();
    if(b>0.02)return false;
    I window=sym(2*b), speed=I(0.5,1);
    V vel{sym(2.5),speed,sym(2.5)};
    for(int j=0;j<4;j++){
        V tube=box+vel*window;
        speed=w+radius(posmul(tube[1]-tau,1.25)); // K < 1.25
        if(speed.lo()<=0)return false;
        vel=field(tube); vel[1]=speed;
        window=radius((box[1]-tau)*recip(speed));
    }
    out.time=t+(tau-box[1])*recip(speed);
    if(!out.time.good() || out.time.lo()<=9.5121 || out.time.hi()>=12.7819)return false;
    I rx=vel[0]*recip(speed),rz=vel[2]*recip(speed);
    int dx=a.src==3?0:1; // H0 to H1
    V offset=B.point()-V{posmul(tau,dx),tau,tau};
    auto evaluate=[&](I U,I S,I cx,I cz){
        V row{U,-(U*rx+S*rz),S};
        I z=U*(offset[0]-cx)+S*(offset[2]-cz)+row[1]*offset[1];
        for(int j=0;j<B.size;j++)z=z+radius(dot(row,B.gen[j]));
        return z;
    };
    out.p[0]=evaluate(1,0,0,0); out.p[1]=evaluate(0,1,0,0);
    for(I v:out.p)if(!v.good() || v.lo()<=0 || v.hi()>=6.28)return false;
    for(int i=0;i<(a.src?1:2);i++){
        const Chart& M=charts[i?0:a.src+1];
        auto coord=[&](int j){return evaluate(M.inv[j][0],M.inv[j][1],M.center[0],M.center[1]);};
        out.u[i]=coord(0);out.s[i]=coord(1);
        if(!out.u[i].good() || !out.s[i].good())return false;
        bool flip=(a.src==7 || i==1);
        I u=flip?-out.u[i]:out.u[i];
        if(a.u-a.r==-1 && u.hi()>=-1)return false;
        if(a.u+a.r==1 && u.lo()<=1)return false;
        if(u.lo()<=1 && u.hi()>=-1 && out.s[i].mag()>=0.90)return false;
    }
    return true;
}
struct Record{
    long count=0;
    int depth=0;
    double low=100,high=0,pmin=100,pmax=0;
    double sides[2]{1e9,1e9}, heights[2]{0,0};
    void update(Cell a,int d,Output& z){
        count++;depth=max(depth,d);
        low=min(low,z.time.lo());high=max(high,z.time.hi());
        for(I v:z.p){pmin=min(pmin,v.lo());pmax=max(pmax,v.hi());}
        for(int i=0;i<(a.src?1:2);i++){
            I u=(a.src==7||i)?-z.u[i]:z.u[i];
            if(a.u-a.r==-1)sides[i]=min(sides[i],-u.hi());
            if(a.u+a.r==1)sides[i]=min(sides[i],u.lo());
            if(u.lo()<=1 && u.hi()>=-1)heights[i]=max(heights[i],z.s[i].mag());
        }
    }
};
Record logbook[8];
void check(Cell a,int d){
    Output z;
    if(integrate(a,z)){
        #pragma omp critical
        logbook[a.src].update(a,d,z);
        return;
    }
    if(d>=32){
        fprintf(stderr,"unresolved %d %.17g %.17g %.17g %.17g\n",a.src,a.u,a.r,a.s,a.t);abort();
    }
    const Chart& M=charts[a.src];
    Cell left=a,right=a;
    if(a.r*M.width[0].hi()>=a.t*M.width[1].hi()){
        left.r=right.r=a.r/2;left.u-=left.r;right.u+=right.r;
    }else{
        left.t=right.t=a.t/2;left.s-=left.t;right.s+=right.t;
    }
    check(left,d+1);check(right,d+1);
}
int main(int argc,char** argv){
    initialize(); fpcheck();
    int start=argc>1?atoi(argv[1]):0,stop=argc>2?atoi(argv[2]):8;
    for(int i=start;i<stop;i++){
        double before=omp_get_wtime();
        int nu=1,ns=1;
        while(charts[i].width[0].hi()/nu>0.00026)nu*=2;
        while(charts[i].width[1].hi()/ns>0.00026)ns*=2;
        #pragma omp parallel num_threads(4)
        {
            rounding();
            #pragma omp for schedule(dynamic)
            for(int j=0;j<nu*ns;j++){
                check({i,(2.*(j%nu)+1)/nu-1,1./nu,(2.*(j/nu)+1)/ns-1,1./ns},0);
            }
            fpcheck();
        }
        auto& L=logbook[i];
        assert(L.count>=nu*ns && L.pmin>0 && L.pmax<6.28 && L.low>9.5121 && L.high<12.7819);
        for(int j=0;j<(i?1:2);j++)assert(L.sides[j]>1 && L.sides[j]<1e9 && L.heights[j]>0 && L.heights[j]<0.90);
        printf("%s grid %dx%d leaves %ld depth %d time [%.17g,%.17g] p [%.17g,%.17g] wall %.2f s\n",charts[i].name,nu,ns,L.count,L.depth,L.low,L.high,L.pmin,L.pmax,omp_get_wtime()-before);
        for(int j=0;j<(i?1:2);j++)
            printf(" -> %s sign %c exit min %.17g strip |s| max %.17g\n",charts[j?0:i+1].name,(i==7||j)?'-':'+',L.sides[j],L.heights[j]);
        fflush(stdout);
    }
}
