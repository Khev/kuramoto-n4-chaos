// Independent CAPD verification of the covering relations claimed for the N=4 Kuramoto model.
// Written from README.md + hsets.json + the ODE only; the original code/ directory was not consulted.
//
// Phase differences p1=th1-th0, p2=th2-th1, p3=th3-th2, k=K/4=23/80, omega gaps = 2/3.
// Section: p2 = 0 mod 2pi, crossed upward. P = first return map, computed in the lift (p2: 0 -> 2pi).
//
//   ./capd_check cover SRC DST   conditions (i),(ii),(iii), first return, return time, transversality
//   ./capd_check c1 SRC DST      C^1 pass (ICnOdeSolver): DP over all of |SRC| in h-set coordinates
//   ./capd_check static          h-set disjointness, sigma-symmetry of the data, entropy arithmetic
//   ./capd_check center          rigorous P(centre) for every h-set (for comparison with float code)
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <map>
#include <string>
#include <functional>
#include <algorithm>
#include "capd/capdlib.h"
using namespace capd;
using namespace std;

static double envd(const char* n,double d){ const char* e=getenv(n); return e?atof(e):d; }
static const int ORDER = (int)envd("ORDER",12);
static const double MINM = envd("MINM",0); // keep bisecting until the margin of (i),(iii) reaches MINM
static const double TOL = envd("TOL",1e-14);   // step-control tolerance: affects cost/width only, never rigour
typedef capd::autodiff::Node Node;
// params: k=K/4, w=omega gap. Each sine is one shared node of the DAG.
void field(Node, Node x[], int, Node f[], int, Node par[], int) {
  Node pq = x[0]+x[1], qr = x[1]+x[2];
  Node sp = sin(x[0]), sq = sin(x[1]), sr = sin(x[2]), spq = sin(pq), sqr_ = sin(qr), spqr = sin(pq+x[2]);
  f[0] = par[1] + par[0]*(sq + sqr_ - spq - spqr - 2*sp);
  f[1] = par[1] + par[0]*(sp + sr - spq - sqr_ - 2*sq);
  f[2] = par[1] + par[0]*(sq + spq - sqr_ - spqr - 2*sr);
}
void setPar(IMap& vf) { vf.setParameter(0, interval(23.)/interval(80.)); vf.setParameter(1, interval(2.)/interval(3.)); }

// ---------- exact decimal strings -> enclosing intervals (no reliance on library string parsing)
interval dec(string s) {
  bool neg = false; size_t i = 0;
  if (s[0]=='-') { neg = true; i = 1; }
  interval v(0.); int frac = -1;
  for (; i < s.size(); ++i) {
    if (s[i]=='.') { if (frac>=0) throw runtime_error("bad decimal "+s); frac = 0; continue; }
    if (s[i]<'0' || s[i]>'9') throw runtime_error("bad decimal "+s);
    v = v*interval(10.) + interval(double(s[i]-'0'));
    if (frac>=0) ++frac;
  }
  interval d(1.); for (int j=0;j<frac;++j) d = d*interval(10.);
  v = v/d;
  return neg ? -v : v;
}

struct HSet { string name; string raw[8]; interval c[2], eu[2], es[2], hu, hs; };

vector<HSet> load(const string& fn) {
  ifstream f(fn); if (!f) throw runtime_error("cannot open "+fn);
  stringstream ss; ss << f.rdbuf(); string t = ss.str();
  vector<string> tok;
  for (size_t i = t.find('"'); i != string::npos; ) {
    size_t j = t.find('"', i+1); tok.push_back(t.substr(i+1, j-i-1)); i = t.find('"', j+1);
  }
  if (tok.size()%12) throw runtime_error("unexpected hsets.json layout");
  vector<HSet> v;
  for (size_t i=0;i<tok.size();i+=12) {
    if (tok[i+1]!="center" || tok[i+4]!="frame_cols_eu_es" || tok[i+9]!="half_widths_u_s")
      throw runtime_error("unexpected hsets.json layout");
    HSet h; h.name = tok[i];
    const int idx[8] = {2,3,5,6,7,8,10,11};
    for (int j=0;j<8;++j) h.raw[j] = tok[i+idx[j]];
    h.c[0]=dec(h.raw[0]); h.c[1]=dec(h.raw[1]);
    h.eu[0]=dec(h.raw[2]); h.eu[1]=dec(h.raw[3]);
    h.es[0]=dec(h.raw[4]); h.es[1]=dec(h.raw[5]);
    h.hu=dec(h.raw[6]); h.hs=dec(h.raw[7]);
    v.push_back(h);
  }
  return v;
}

const HSet& get(const vector<HSet>& v, const string& n) {
  for (auto& h : v) if (h.name==n) return h;
  throw runtime_error("no h-set "+n);
}

struct Box { double u0,u1,s0,s1; int depth; };   // in units of the h-set, dyadic-friendly doubles

// centre (thin), linear part (thin), symmetric r0, small remainder r with 0 in r
struct Init { IVector x, r0, r; IMatrix C; };
Init makeInit(const HSet& h, const Box& b) {
  Init I{IVector(3),IVector(3),IVector(3),IMatrix(3,3)};
  interval U(b.u0,b.u1), S(b.s0,b.s1);
  double um = U.mid().leftBound(), sm = S.mid().leftBound();
  interval cu = h.hu*interval(um), cs = h.hs*interval(sm);
  I.r0[0] = h.hu*(U-interval(um)); I.r0[1] = h.hs*(S-interval(sm)); I.r0[2] = interval(0.);
  I.r0[0] = intervalHull(I.r0[0], -I.r0[0]); I.r0[1] = intervalHull(I.r0[1], -I.r0[1]);
  const int row[2] = {0,2};
  I.C.clear();
  for (int j=0;j<2;++j) {
    int i = row[j];
    interval xc = h.c[j] + cu*h.eu[j] + cs*h.es[j];
    double xm = xc.mid().leftBound(), a = h.eu[j].mid().leftBound(), d = h.es[j].mid().leftBound();
    I.x[i] = interval(xm);
    I.C[i][0] = interval(a); I.C[i][1] = interval(d);
    I.r[i] = (xc-interval(xm)) + (h.eu[j]-interval(a))*I.r0[0] + (h.es[j]-interval(d))*I.r0[1];
    I.r[i] = intervalHull(I.r[i], -I.r[i]);
  }
  I.x[1] = interval(0.); I.C[1][2] = interval(1.); I.r[1] = interval(0.);
  return I;
}

// affine chart of h-set M (translated by 2pi*(n1,n3)): A*(p - x0) = (u, s, (p2-2pi))
void chart(const HSet& m, int n1, int n3, IVector& x0, IMatrix& A) {
  interval tp = interval(2.)*interval::pi();
  x0 = IVector(3); A = IMatrix(3,3); A.clear();
  x0[0] = m.c[0] + tp*interval(double(n1)); x0[1] = tp; x0[2] = m.c[1] + tp*interval(double(n3));
  interval det = m.eu[0]*m.es[1] - m.eu[1]*m.es[0];
  if (det.contains(0.)) throw runtime_error("singular frame");
  A[0][0] =  m.es[1]/det/m.hu; A[0][2] = -m.es[0]/det/m.hu;
  A[1][0] = -m.eu[1]/det/m.hs; A[1][2] =  m.eu[0]/det/m.hs;
  A[2][1] = interval(1.);
}

struct Sys {
  IMap vf; IOdeSolver solver; ICoordinateSection sec; IPoincareMap pm; IOdeSolver solver2;
  Sys() : vf(field,3,3,2), solver(vf,ORDER), sec(3,1,interval(2.)*interval::pi()),
          pm(solver,sec,poincare::MinusPlus), solver2(vf,ORDER) {
    setPar(vf);
    solver.setAbsoluteTolerance(TOL); solver.setRelativeTolerance(TOL);
    solver2.setAbsoluteTolerance(TOL); solver2.setRelativeTolerance(TOL);
  }
};

struct FR { bool ok; string why; double start, cross; interval T; IVector f; };

// Explicit first-return check on the torus, with step enclosures of ICnOdeSolver/IOdeSolver.
// Phase 0: enclosures touch {p2<=0}: need p2'>0 there (so p2 leaves 0 upward), and p2<2pi.
// Phase 1: enclosures inside (0,2pi): no section point at all.
// Phase 2: enclosures touch {p2>=2pi}: need p2'>0 and p2>0 until the whole set has p2>2pi.
// Hence every trajectory meets {p2=0 mod 2pi} exactly once in (0,t_end], transversally and upward.
FR firstReturn(Sys& S, const Init& I) {
  FR R{false,"",1e300,1e300,interval(0.),IVector(3)};
  const interval tp = interval(2.)*interval::pi();
  C0HOTripletonSet s(I.x, I.C, I.r0, I.r);
  IVector f0 = S.vf(IVector(s));
  R.start = f0[1].leftBound();
  if (!(f0[1].leftBound()>0)) { R.why="start not transversal"; return R; }
  int phase = 0; double tlo = -1;
  for (int n=0;n<2000;++n) {
    double t0 = s.getCurrentTime().leftBound();
    s.move(S.solver2);
    IVector e = s.getLastEnclosure();
    double f = S.vf(e)[1].leftBound();
    bool low = !(e[1].leftBound()>0), high = !(e[1].rightBound()<tp.leftBound());
    if (low && high) { R.why="enclosure spans both sheets"; return R; }
    if (low) {
      if (phase!=0) { R.why="returned near p2=0"; return R; }
      if (!(f>0)) { R.why="p2' not >0 near start"; return R; }
      R.start = std::min(R.start,f);
    } else if (!high) {
      if (phase==2) { R.why="left the crossing zone backwards"; return R; }
      phase = 1;
    } else {
      if (phase==0) { R.why="no intermediate phase"; return R; }
      phase = 2; if (tlo<0) tlo = t0;
      if (!(f>0)) { R.why="p2' not >0 near crossing"; return R; }
      R.cross = std::min(R.cross,f);
      if (IVector(s)[1].leftBound() > tp.rightBound()) {
        R.ok = true; R.T = interval(tlo, s.getCurrentTime().rightBound()); R.f = S.vf(IVector(s)); return R;
      }
    }
  }
  R.why = "too many steps"; return R;
}

interval R0f(const FR& r, int i) { return interval(mid(r.f[i]).leftBound()); }
struct Img { bool ok; string why; interval U,V,T; double fs, fc; };

Img image(Sys& S, const HSet& h, const Box& b, const IVector& x0, const IMatrix& A) {
  Img R{false,"",interval(0.),interval(0.),interval(0.),0,0};
  try {
    Init I = makeInit(h,b);
    FR fr = firstReturn(S,I);
    if (!fr.ok) { R.why = fr.why; return R; }
    C0HOTripletonSet s(I.x, I.C, I.r0, I.r);
    // Image points have p2 = 2pi exactly, so adding beta*(p2-2pi) to a row of the chart changes nothing for
    // ANY number beta. beta := -(A_i.f)/f_2 at an approximate crossing point makes the row blind to the flow
    // direction, which removes the first-order (return time)x(position) overestimate. beta need not be accurate.
    IMatrix B = A;
    for (int i=0;i<2;++i) {
      double be = -mid((A[i][0]*R0f(fr,0)+A[i][2]*R0f(fr,2))/R0f(fr,1)).leftBound();
      B[i][1] = interval(be);
    }
    IVector y = S.pm(s, x0, B, R.T);
    if (!intersection(R.T, fr.T, R.T)) throw runtime_error("inconsistent return times");
    R.U = y[0]; R.V = y[1]; R.fs = fr.start; R.fc = fr.cross; R.ok = true;
  } catch (exception& e) { R.why = string(e.what()).substr(0,120); }
  return R;
}

double lo(const interval& x){ return x.leftBound(); }
double hi(const interval& x){ return x.rightBound(); }
double mag(const interval& x){ return std::max(fabs(lo(x)),fabs(hi(x))); }

struct Acc { long boxes=0, fails=0; double Tlo=1e300,Thi=-1e300, fs=1e300, fc=1e300; string why;
  void add(const Img& m){ ++boxes; Tlo=std::min(Tlo,lo(m.T)); Thi=std::max(Thi,hi(m.T)); fs=std::min(fs,m.fs); fc=std::min(fc,m.fc);} };

// adaptive cover of a rectangle/segment/line; good(img) must hold on every leaf
bool cover(Sys& S, const HSet& h, const IVector& x0, const IMatrix& A, vector<Box> st,
           function<bool(const Img&)> good, function<void(const Img&)> acc, Acc& a, int maxDepth=(int)envd("DEPTH",14)) {
  bool ok = true;
  while (!st.empty()) {
    Box b = st.back(); st.pop_back();
    Img m = image(S,h,b,x0,A);
    if (m.ok && good(m)) { a.add(m); acc(m); continue; }
    if (b.depth>=maxDepth) { ok=false; ++a.fails; if (a.why.empty()) a.why = m.ok ? "condition violated/undecided" : m.why; continue; }
    double um=.5*(b.u0+b.u1), sm=.5*(b.s0+b.s1);
    double du=(b.u1-b.u0)*hi(h.hu), ds=(b.s1-b.s0)*hi(h.hs);
    if (3*du >= ds) { st.push_back({b.u0,um,b.s0,b.s1,b.depth+1}); st.push_back({um,b.u1,b.s0,b.s1,b.depth+1}); }
    else            { st.push_back({b.u0,b.u1,b.s0,sm,b.depth+1}); st.push_back({b.u0,b.u1,sm,b.s1,b.depth+1}); }
  }
  return ok;
}

vector<Box> grid(double u0,double u1,int nu,double s0,double s1,int ns) {
  vector<Box> v; auto g=[](double a,double b,int i,int n){ return i==n? b : a+(b-a)*i/n; };
  for (int i=0;i<nu;++i) for (int j=0;j<ns;++j) v.push_back({g(u0,u1,i,nu),g(u0,u1,i+1,nu),g(s0,s1,j,ns),g(s0,s1,j+1,ns),0});
  return v;
}
int pieces(const interval& h, double full){ return std::max(1,(int)ceil(2*hi(h)/full)); }

void shiftOf(Sys& S, const HSet& h, const HSet& m, int& n1, int& n3) {  // non-rigorous guess of the lift
  Init I = makeInit(h,{0,0,0,0,0}); C0HOTripletonSet s(I.x,I.C,I.r0,I.r); interval T;
  IVector y = S.pm(s,T);
  n1 = (int)lround((mid(y[0]).leftBound()-mid(m.c[0]).leftBound())/(2*M_PI));
  n3 = (int)lround((mid(y[2]).leftBound()-mid(m.c[1]).leftBound())/(2*M_PI));
}

int doCover(const vector<HSet>& H, const string& a, const string& b) {
  Sys S; const HSet &h=get(H,a), &m=get(H,b); int n1,n3; shiftOf(S,h,m,n1,n3);
  IVector x0; IMatrix A; chart(m,n1,n3,x0,A);
  const double DU=envd("DU",2e-4), DS=envd("DS",1e-3);            // full box sizes (absolute)
  int nu=pieces(h.hu,DU), ns=pieces(h.hs,DS);
  Acc acc;
  // (ii) vertical edges u=-1, u=+1
  double e[2]={1e300,1e300}; int sgn[2]={0,0}; bool ok2=true; interval EU[2];
  for (int k=0;k<2;++k) {
    double u = k?1:-1; bool first=true;
    for (int sg=-1; sg<=1; sg+=2) {           // decide the side from the first piece, then demand it everywhere
      Img t = image(S,h,{u,u,0,0,0},x0,A);
      if (t.ok && ((sg<0 && hi(t.U)<-1) || (sg>0 && lo(t.U)>1))) sgn[k]=sg;
    }
    int sg=sgn[k];
    if (!sg) { ok2=false; continue; }
    ok2 &= cover(S,h,x0,A,grid(u,u,1,-1,1,ns),
      [&](const Img& i){ return sg<0 ? hi(i.U)<-1 : lo(i.U)>1; },
      [&](const Img& i){ e[k]=std::min(e[k], sg<0 ? -hi(i.U)-1 : lo(i.U)-1); EU[k]= first? i.U : intervalHull(EU[k],i.U); first=false; }, acc);
  }
  ok2 &= sgn[0]*sgn[1]==-1;
  double m2=std::min(e[0],e[1]);
  // (i) middle line s=0
  double m1=1e300; auto strip=[](const Img& i){ return hi(i.U)<-1 || lo(i.U)>1 || (mag(i.V)<1 && 1-mag(i.V)>=MINM); };
  auto upd=[](double& mm){ return [&mm](const Img& i){ if(!(hi(i.U)<-1 || lo(i.U)>1)) mm=std::min(mm,1-mag(i.V)); }; };
  bool ok1=cover(S,h,x0,A,grid(-1,1,nu,0,0,1),strip,upd(m1),acc);
  // (iii) on ALL of |N| : P(|N|) misses M+ = {|u|<=1,|s|=1}   (no Jordan-curve argument needed)
  double m3=1e300; Acc full;
  bool ok3=cover(S,h,x0,A,grid(-1,1,nu,-1,1,ns),strip,upd(m3),full);
  bool pass=ok1&&ok2&&ok3;
  cout.precision(6);
  cout<<"COVER "<<a<<" => "<<b<<" "<<(pass?"PASS":"FAIL")<<" shift=("<<n1<<","<<n3<<")"
      <<" i="<<m1<<" ii="<<m2<<" iii="<<m3
      <<" uL=["<<lo(EU[0])<<","<<hi(EU[0])<<"] uR=["<<lo(EU[1])<<","<<hi(EU[1])<<"]"
      <<setprecision(9)<<" T=["<<full.Tlo<<","<<full.Thi<<"]"<<setprecision(6)
      <<" p2dot_start="<<full.fs<<" p2dot_cross="<<full.fc
      <<" boxes2D="<<full.boxes<<" boxes1D="<<acc.boxes<<" fails="<<full.fails+acc.fails
      <<" flags="<<ok1<<ok2<<ok3<<" why="<<(full.why.empty()?acc.why:full.why)<<endl;
  return pass?0:1;
}

// C^1 pass with ICnOdeSolver / ICnPoincareMap, degree-1 jets, on a cover of all of |N|.
int doC1(const vector<HSet>& H, const string& a, const string& b) {
  IMap vf(field,3,3,2,1); setPar(vf);
  ICnOdeSolver solver(vf,ORDER); solver.setAbsoluteTolerance(TOL); solver.setRelativeTolerance(TOL); ICoordinateSection sec(3,1,interval(2.)*interval::pi());
  ICnPoincareMap pm(solver,sec,poincare::MinusPlus);
  const HSet &h=get(H,a), &m=get(H,b);
  IVector x0; IMatrix A; chart(m,0,0,x0,A);
  IMatrix F(3,3); F.clear();
  F[0][0]=h.eu[0]*h.hu; F[0][1]=h.es[0]*h.hs; F[2][0]=h.eu[1]*h.hu; F[2][1]=h.es[1]*h.hs; F[1][2]=interval(1.);
  interval D[2][2]; bool first=true; long n=0,fails=0; double fc=1e300; interval det; string why; double mn=1e300;
  vector<Box> st=grid(-1,1,pieces(h.hu,1e-4),-1,1,pieces(h.hs,5e-4));
  while(!st.empty()){
    Box bx=st.back(); st.pop_back();
    try {
      Init I=makeInit(h,bx); CnRect2Set s(I.x,I.C,I.r0,I.r,1);
      IJet jet(3,3,1); interval T; IVector y=pm(s,jet,T);
      IMatrix DP=pm.computeDP(y,IMatrix(jet),T); IMatrix G=A*DP*F;
      double f=vf(y)[1].leftBound(); if(!(f>0)) throw runtime_error("no transversality at image");
      if (G[0][0].contains(0.)) throw runtime_error("du'/du contains 0");
      fc=std::min(fc,f); mn=std::min(mn,std::min(fabs(lo(G[0][0])),fabs(hi(G[0][0]))));
      interval d=DP[0][0]*DP[2][2]-DP[0][2]*DP[2][0];
      for(int i=0;i<2;++i)for(int j=0;j<2;++j) D[i][j]= first?G[i][j]:intervalHull(D[i][j],G[i][j]);
      det= first? d : intervalHull(det,d); first=false; ++n;
    } catch(exception& e) {
      if (bx.depth>=8) { ++fails; if(why.empty()) why=string(e.what()).substr(0,100); continue; }
      double um=.5*(bx.u0+bx.u1), sm=.5*(bx.s0+bx.s1);
      for(int i=0;i<2;++i)for(int j=0;j<2;++j) st.push_back({i?um:bx.u0,i?bx.u1:um,j?sm:bx.s0,j?bx.s1:sm,bx.depth+1});
    }
  }
  bool pass=!fails && !D[0][0].contains(0.);
  cout.precision(5);
  cout<<"C1 "<<a<<" => "<<b<<" "<<(pass?"PASS":"FAIL")<<" min|du'/du|="<<mn<<" du'/du="<<D[0][0]<<" du'/ds="<<D[0][1]
      <<" ds'/du="<<D[1][0]<<" ds'/ds="<<D[1][1]<<" detDP="<<det<<" p2dot_image>="<<fc<<" boxes="<<n<<" fails="<<fails<<" "<<why<<endl;
  return pass?0:1;
}

int doStatic(const vector<HSet>& H) {
  const interval tp=interval(2.)*interval::pi(); int bad=0; double best=1e300; string who; long pairs=0;
  cout.precision(6);
  auto rad=[](const HSet& h,const interval n[2]){ return h.hu*abs(n[0]*h.eu[0]+n[1]*h.eu[1])+h.hs*abs(n[0]*h.es[0]+n[1]*h.es[1]); };
  for(auto& h:H) for(int j=0;j<2;++j) {       // shifts -1,0,1 suffice if every set lies in (0,2pi)^2
    interval r=h.hu*abs(h.eu[j])+h.hs*abs(h.es[j]);
    if(!(lo(h.c[j]-r)>0 && hi(h.c[j]+r)<lo(tp))) { cout<<"STATIC "<<h.name<<" not inside (0,2pi)^2\n"; ++bad; }
  }
  for(size_t i=0;i<H.size();++i) for(size_t j=i;j<H.size();++j) {
    if(i!=j) ++pairs; double gp=1e300;
    for(int a=-1;a<=1;++a) for(int b=-1;b<=1;++b) {
      if(i==j && a==0 && b==0) continue;
      interval d[2]={H[i].c[0]-H[j].c[0]-tp*interval(double(a)), H[i].c[1]-H[j].c[1]-tp*interval(double(b))};
      double g=-1e300;
      for(int q=0;q<4;++q){ const HSet& h=q<2?H[i]:H[j]; const interval* e=q%2?h.es:h.eu;
        interval n[2]={-e[1],e[0]}; interval len=sqrt(sqr(n[0])+sqr(n[1]));
        g=std::max(g, lo((abs(n[0]*d[0]+n[1]*d[1])-rad(H[i],n)-rad(H[j],n))/len)); }
      gp=std::min(gp,g);
    }
    if(!(gp>0)) { ++bad; cout<<"STATIC NOT SEPARATED "<<H[i].name<<" "<<H[j].name<<" gap "<<gp<<endl; }
    if(gp<best){best=gp; who=H[i].name+" / "+H[j].name;}
  }
  cout<<"STATIC disjoint "<<(bad?"FAIL":"PASS")<<" sets="<<H.size()<<" pairs="<<pairs<<" min_gap="<<best<<" at "<<who<<endl;
  int sb=0;
  for(auto& h:H) if(h.name[0]!='s') { const HSet& t=get(H,"s"+h.name);
    const int sw[8]={1,0,3,2,5,4,6,7}; for(int j=0;j<8;++j) if(h.raw[j]!=t.raw[sw[j]]) ++sb; }
  cout<<"STATIC sigma-data (exact string swap) "<<(sb?"FAIL":"PASS")<<endl;
  // 16-vertex graph: loops at N1,sN1 and two connecting paths of length 8: det(1-A/x)=(1-1/x)^2-x^-16
  interval x=interval(123.)/interval(100.), q=sqr(x-interval(1.)); for(int i=0;i<14;++i) q=q*x;
  interval ent=log(x)/(interval(12782.)/interval(1000.));
  cout<<"STATIC (x-1)^2 x^14 at 1.23 = "<<q<<" (<1 => rho>1.23) "<<(hi(q)<1?"PASS":"FAIL")
      <<"; log(1.23)="<<log(x)<<"; log(1.23)/12.782="<<ent<<" "<<(lo(ent)>0.016?"PASS":"FAIL")<<endl;
  return bad||sb||!(hi(q)<1)||!(lo(ent)>0.016);
}

int doCenter(const vector<HSet>& H) {
  Sys S; cout.precision(15);
  for(auto& h:H){ Init I=makeInit(h,{0,0,0,0,0}); C0HOTripletonSet s(I.x,I.C,I.r0,I.r); interval T; IVector y=S.pm(s,T);
    cout<<"CENTER "<<h.name<<" "<<lo(y[0])<<" "<<hi(y[0])<<" "<<lo(y[2])<<" "<<hi(y[2])<<" "<<lo(T)<<" "<<hi(T)<<endl; }
  return 0;
}

// single-box diagnostic: image widths for a box of absolute full size du x ds centred at (u,s)
int doBox(const vector<HSet>& H, const string& a, const string& b, double u, double sc, double du, double ds) {
  Sys S; const HSet &h=get(H,a), &m=get(H,b); int n1,n3; shiftOf(S,h,m,n1,n3); IVector x0; IMatrix A; chart(m,n1,n3,x0,A);
  double ru=.5*du/hi(h.hu), rs=.5*ds/hi(h.hs);
  Img i=image(S,h,{u-ru,u+ru,sc-rs,sc+rs,0},x0,A);
  cout<<"BOX du="<<du<<" ds="<<ds<<" U="<<i.U<<" V="<<i.V<<" wV="<<diam(i.V).rightBound()<<" "<<i.why<<endl; return 0;
}

int main(int c, char** v) {
  try {
    const char* e=getenv("HSETS");
    auto H=load(e?e:"../hsets.json");
    string m=c>1?v[1]:"";
    if(m=="cover"&&c==4) return doCover(H,v[2],v[3]);
    if(m=="c1"&&c==4) return doC1(H,v[2],v[3]);
    if(m=="box"&&c==8) return doBox(H,v[2],v[3],atof(v[4]),atof(v[5]),atof(v[6]),atof(v[7]));
    if(m=="static") return doStatic(H);
    if(m=="center") return doCenter(H);
    cerr<<"usage: cover A B | c1 A B | static | center\n"; return 2;
  } catch(exception& e){ cerr<<"EXCEPTION "<<e.what()<<endl; return 3; }
}
