// Rigorous branch-and-bound for Kazarinoff's 2*sqrt(2) conjecture on the compact remainder.
// Shape space: V1=(0,0,0), V2=(1,0,0) longest edge (diam=1), V3=(x3,y3,0), y3>=0, V4=(x4,y4,z4), z4>=0.
// Every tetrahedron is similar to one with these coordinates and all edges <= 1.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <cfenv>
#include <cstring>
using namespace std;
#ifndef USE_ED2
#define USE_ED2 1
#endif
#ifndef NMIT
#define NMIT 400
#endif

// ---------- interval arithmetic with outward widening (rigorous: IEEE ops are correctly rounded) ----------
static inline double dn(double x){ return nextafter(x,-INFINITY); }
static inline double up(double x){ return nextafter(x, INFINITY); }
struct I{ double lo,hi; };
static inline I mk(double a){ return {a,a}; }
static inline I mk(double a,double b){ return {a,b}; }
static inline I operator+(I a,I b){ return {dn(a.lo+b.lo),up(a.hi+b.hi)}; }
static inline I operator-(I a,I b){ return {dn(a.lo-b.hi),up(a.hi-b.lo)}; }
static inline I operator-(I a){ return {-a.hi,-a.lo}; }
static inline I operator*(I a,I b){
  double p[4]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
  for(int k=0;k<4;k++) if(std::isnan(p[k])) return {-INFINITY,INFINITY};
  return {dn(*min_element(p,p+4)),up(*max_element(p,p+4))};
}
static inline I sq(I a){
  double l=a.lo*a.lo,h=a.hi*a.hi;
  if(a.lo>=0) return {dn(l),up(h)};
  if(a.hi<=0) return {dn(h),up(l)};
  return {0.0,up(max(l,h))};
}
static inline I divpos(I a,I b){ // requires b.lo>0
  if(!(b.lo>0)) return {-INFINITY,INFINITY};
  double p[4]={a.lo/b.lo,a.lo/b.hi,a.hi/b.lo,a.hi/b.hi};
  for(int k=0;k<4;k++) if(std::isnan(p[k])) return {-INFINITY,INFINITY};
  return {dn(*min_element(p,p+4)),up(*max_element(p,p+4))};
}
static inline I isqrt(I a){ return {a.lo<=0?0.0:dn(sqrt(a.lo)), up(sqrt(max(a.hi,0.0)))}; }
static inline I imax(I a,I b){ return {max(a.lo,b.lo),max(a.hi,b.hi)}; }
struct V3{ I x,y,z; };
static inline V3 operator-(V3 a,V3 b){ return {a.x-b.x,a.y-b.y,a.z-b.z}; }
static inline I dot(V3 a,V3 b){ return a.x*b.x+a.y*b.y+a.z*b.z; }
static inline V3 cross(V3 a,V3 b){ return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
static const I S2 = {dn(2*sqrt(2.0)),up(2*sqrt(2.0))};   // 2*sqrt(2) enclosure
static const I R2 = {dn(sqrt(2.0)),up(sqrt(2.0))};
static const I ONEP2S2 = {dn(1+2*sqrt(2.0)),up(1+2*sqrt(2.0))};

// ---------- geometry of a box ----------
struct Box{ double lo[5],hi[5]; double u[4][3]; int hasU=0; double Q[3]; };
struct Geo{ V3 V[4]; I e2[4][4], e[4][4], det, H[4], cr[4]; };
static const int FACE[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}}; // face opposite vertex i
static Geo geo(const Box&b){
  Geo g; I x3=mk(b.lo[0],b.hi[0]),y3=mk(b.lo[1],b.hi[1]),x4=mk(b.lo[2],b.hi[2]),y4=mk(b.lo[3],b.hi[3]),z4=mk(b.lo[4],b.hi[4]);
  g.V[0]={mk(0),mk(0),mk(0)}; g.V[1]={mk(1),mk(0),mk(0)}; g.V[2]={x3,y3,mk(0)}; g.V[3]={x4,y4,z4};
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){ if(i==j){g.e2[i][j]=mk(0);g.e[i][j]=mk(0);continue;}
    V3 d=g.V[i]-g.V[j]; g.e2[i][j]=sq(d.x)+sq(d.y)+sq(d.z); g.e[i][j]=isqrt(g.e2[i][j]); }
  g.det = y3*z4;                                   // 6*Vol  (exact formula for this frame, >=0)
  for(int i=0;i<4;i++){ const int*f=FACE[i]; V3 c=cross(g.V[f[1]]-g.V[f[0]],g.V[f[2]]-g.V[f[0]]);
    g.cr[i]=isqrt(sq(c.x)+sq(c.y)+sq(c.z));        // 2*area of face i
    g.H[i]= g.cr[i].lo>0 ? divpos(g.det,g.cr[i]) : mk(0,INFINITY); }
  // tighten: H4 = z4 exactly (face 4 lies in z=0), H_i <= dist(V_i, any edge line of its face) <= edges
  g.H[3]= {max(g.H[3].lo,z4.lo), min(g.H[3].hi,z4.hi)};
  for(int i=0;i<4;i++) for(int k=0;k<3;k++){ int j=FACE[i][k]; g.H[i].hi=min(g.H[i].hi,g.e[i][j].hi); }
  return g;
}
// ---------- certified tests (each returns true only if the test holds for EVERY shape in the box) ----------
static bool invalid(const Geo&g){ for(int i=0;i<4;i++)for(int j=i+1;j<4;j++) if(g.e2[i][j].lo>1.0) return true; return false; }
static bool flat(const Geo&g){ return up(g.det.hi/6.0) < 1.0/6367.0 * (1-1e-9); }
static bool testT(const Geo&g){
  I best=imax(imax(g.e[0][1]+g.e[2][3],g.e[0][2]+g.e[1][3]),g.e[0][3]+g.e[1][2]);
  double mh=0; for(int i=0;i<4;i++) mh=max(mh,g.H[i].hi);
  return best.lo >= (S2*mk(mh)).hi;
}
static bool testC(const Geo&g){
  for(int k=0;k<4;k++){ double mh=0; for(int i=0;i<4;i++) if(i!=k) mh=max(mh,g.H[i].hi);
    if(g.H[k].lo >= (S2*mk(mh)).hi) return true; }
  return false;
}
static I dline(V3 P,V3 A,V3 B){ // distance from P to line AB, interval
  V3 d=B-A, c=cross(P-A,d); I n2=sq(c.x)+sq(c.y)+sq(c.z), l2=dot(d,d);
  if(l2.lo<=0) return mk(0,INFINITY);
  return isqrt(divpos(n2,l2));
}
static bool testM(const Geo&g){
  static const int PR[3][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2}};
  for(int p=0;p<3;p++) for(int s=0;s<2;s++){
    int a=PR[p][s?2:0],b=PR[p][s?3:1],k=PR[p][s?0:2],m=PR[p][s?1:3];   // merging pair (k,m), opposite edge (a,b)
    V3 M={ (g.V[k].x+g.V[m].x)*mk(0.5),(g.V[k].y+g.V[m].y)*mk(0.5),(g.V[k].z+g.V[m].z)*mk(0.5)};
    I d=dline(M,g.V[a],g.V[b]); I rhs=ONEP2S2*g.e[k][m];
    if(d.lo>=rhs.hi) return true; }
  return false;
}
static bool testS(const Geo&g){
  for(int a=0;a<4;a++) for(int b=a+1;b<4;b++){ bool ok=true;
    for(int k=0;k<4&&ok;k++){ if(k==a||k==b) continue;
      for(int e: {a,b}){ I v=R2*(g.H[e]-g.H[k]) - g.e[e][k]; if(!(v.lo>=0)){ok=false;break;} } }
    if(ok) return true; }
  return false;
}

// ---------- Theorem ED2, interval version ----------
// For opposite edges ab, km: E=V_a+s(V_b-V_a), F=V_k+s'(V_m-V_k). a0=g(E)>=0 (Thm E), a1=sigma_E(F), b0=g(F)>=0, b1=sigma_F(E).
// min_t max(a0+t a1, b0+(1-t) b1) >= 0  <=  a1>=0 or b1>=0 or a0/|a1| + b0/|b1| >= 1.
static inline V3 lerp(V3 A,V3 B,I s){ V3 d=B-A; return {A.x+d.x*s, A.y+d.y*s, A.z+d.z*s}; }
static inline I norm(V3 a){ return isqrt(sq(a.x)+sq(a.y)+sq(a.z)); }
static bool ed2cell(const Geo&g,int a,int b,int k,int m,I s,I t,int depth){
  V3 E=lerp(g.V[a],g.V[b],s), F=lerp(g.V[k],g.V[m],t);
  I DE=(mk(1)-s)*g.H[a]+s*g.H[b], DF=(mk(1)-t)*g.H[k]+t*g.H[m];
  I gE=mk(0), gF=mk(0); for(int i=0;i<4;i++){ gE=gE+norm(E-g.V[i]); gF=gF+norm(F-g.V[i]); }
  gE=gE-S2*DE; gF=gF-S2*DF;
  double a0=max(0.0,gE.lo), b0=max(0.0,gF.lo);
  V3 FE=F-E, EF=E-F;
  I a1=mk(0); for(int i: {k,m}){ V3 d=E-g.V[i]; I n=norm(d); if(!(n.lo>0)) {a1=mk(-INFINITY,INFINITY);break;} a1=a1+divpos(dot(d,FE),n); }
  a1=a1-S2*(DF-DE);
  I b1=mk(0); for(int i: {a,b}){ V3 d=F-g.V[i]; I n=norm(d); if(!(n.lo>0)) {b1=mk(-INFINITY,INFINITY);break;} b1=b1+divpos(dot(d,EF),n); }
  b1=b1-S2*(DE-DF);
  bool ok=false;
  if(a1.lo>=0 || b1.lo>=0) ok=true;
  else if(std::isfinite(a1.lo)&&std::isfinite(b1.lo)){ I q=divpos(mk(a0),mk(-a1.lo))+divpos(mk(b0),mk(-b1.lo)); ok = q.lo>=1.0; }
  if(ok) return true;
  if(depth<=0) return false;
  I s1={s.lo,0.5*(s.lo+s.hi)}, s2={0.5*(s.lo+s.hi),s.hi}, t1={t.lo,0.5*(t.lo+t.hi)}, t2={0.5*(t.lo+t.hi),t.hi};
  return ed2cell(g,a,b,k,m,s1,t1,depth-1)&&ed2cell(g,a,b,k,m,s1,t2,depth-1)&&ed2cell(g,a,b,k,m,s2,t1,depth-1)&&ed2cell(g,a,b,k,m,s2,t2,depth-1);
}
static bool testED2(const Geo&g){
  static const int PR[3][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2}};
  for(int p=0;p<3;p++){ int a=PR[p][0],b=PR[p][1],k=PR[p][2],m=PR[p][3]; bool all=true;
    const int N=4;
    for(int i=0;i<N&&all;i++) for(int j=0;j<N&&all;j++){
      I s={ (double)i/N, (double)(i+1)/N }, t={ (double)j/N, (double)(j+1)/N };
      if(!ed2cell(g,a,b,k,m,s,t,3)) all=false; }
    if(all) return true; }
  return false;
}

// exact-type certificate: fixed vectors u_i (|u_i|<=1).  Need  N_j = sum_{i!=j} (V_j-V_i).u_i >= 2sqrt2 H_j  for all j.
static bool testCert(const Geo&g,const double u[4][3]){
  for(int j=0;j<4;j++){ I N=mk(0);
    for(int i=0;i<4;i++){ if(i==j) continue; V3 d=g.V[j]-g.V[i]; N=N+d.x*mk(u[i][0])+d.y*mk(u[i][1])+d.z*mk(u[i][2]); }
    I mm=N - S2*g.H[j]; if(!(mm.lo>=0)) return false; }
  return true;
}

// ---------- interval forward-mode AD (5 parameters) for mean-value-form bounds ----------
struct D{ I v; I d[5]; };
static bool DON=true; // derivative propagation on/off (off: value-only evaluation, derivative fields unused)
static inline D dconst(double a){ D r; r.v=mk(a); for(int k=0;k<5;k++) r.d[k]=mk(0); return r; }
static inline D dvar(I v,int k){ D r; r.v=v; for(int q=0;q<5;q++) r.d[q]=mk(q==k?1:0); return r; }
static inline D operator+(const D&a,const D&b){ D r; r.v=a.v+b.v; if(DON) for(int k=0;k<5;k++) r.d[k]=a.d[k]+b.d[k]; return r; }
static inline D operator-(const D&a,const D&b){ D r; r.v=a.v-b.v; if(DON) for(int k=0;k<5;k++) r.d[k]=a.d[k]-b.d[k]; return r; }
static inline D operator*(const D&a,const D&b){ D r; r.v=a.v*b.v; if(DON) for(int k=0;k<5;k++) r.d[k]=a.d[k]*b.v+a.v*b.d[k]; return r; }
static inline D dscale(const D&a,double c){ D r; r.v=a.v*mk(c); if(DON) for(int k=0;k<5;k++) r.d[k]=a.d[k]*mk(c); return r; }
static inline D dsqrt(const D&a){ D r; r.v=isqrt(a.v); I den=r.v*mk(2.0); if(DON) for(int k=0;k<5;k++) r.d[k]= den.lo>0? divpos(a.d[k],den) : mk(-INFINITY,INFINITY); return r; }
static inline D ddiv(const D&a,const D&b){ // b.v.lo>0
  D r; r.v=divpos(a.v,b.v); if(DON){ I b2=b.v*b.v; for(int k=0;k<5;k++) r.d[k]= divpos(a.d[k]*b.v - a.v*b.d[k], b2); } return r; }
// margin m_j = N_j - 2sqrt2*H_j for fixed u, as D over parameter box p (each param an interval with unit derivative)
static void marginsD(const I p[5],const double u[4][3],D m[4]){
  D x3=dvar(p[0],0),y3=dvar(p[1],1),x4=dvar(p[2],2),y4=dvar(p[3],3),z4=dvar(p[4],4),Z=dconst(0),O=dconst(1);
  D V[4][3]={{Z,Z,Z},{O,Z,Z},{x3,y3,Z},{x4,y4,z4}};
  D det=y3*z4;
  for(int j=0;j<4;j++){
    D N=dconst(0);
    for(int i=0;i<4;i++){ if(i==j) continue; for(int k=0;k<3;k++) N=N+ dscale(V[j][k]-V[i][k],u[i][k]); }
    D H;
    if(j==3) H=z4;
    else { const int*f=FACE[j]; D a[3],b[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k]; b[k]=V[f[2]][k]-V[f[0]][k];}
      D c0=a[1]*b[2]-a[2]*b[1], c1=a[2]*b[0]-a[0]*b[2], c2=a[0]*b[1]-a[1]*b[0];
      D n=dsqrt(c0*c0+c1*c1+c2*c2);
      if(!(n.v.lo>0)){ m[j].v=mk(-INFINITY,INFINITY); for(int k=0;k<5;k++) m[j].d[k]=mk(-INFINITY,INFINITY); continue; }
      H=ddiv(det,n); }
    m[j]=N-dscale(H,2*sqrt(2.0));  // NOTE: 2sqrt2 rounded; compensated below by S2 slack
  }
}
static bool testCertMVF(const Box&b,const double u[4][3]){
  I P[5],C[5]; for(int k=0;k<5;k++){ P[k]=mk(b.lo[k],b.hi[k]); double c=0.5*(b.lo[k]+b.hi[k]); C[k]=mk(c); }
  D mb[4],mc[4]; marginsD(P,u,mb); marginsD(C,u,mc);
  for(int j=0;j<4;j++){
    if(!std::isfinite(mc[j].v.lo)||!std::isfinite(mc[j].v.hi)) return false;
    for(int k=0;k<5;k++) if(!std::isfinite(mb[j].d[k].lo)||!std::isfinite(mb[j].d[k].hi)) return false;
    I mv=mc[j].v;                      // value at center (interval, tiny)
    for(int k=0;k<5;k++){ double c=0.5*(b.lo[k]+b.hi[k]); mv=mv+mb[j].d[k]*mk(dn(b.lo[k]-c),up(b.hi[k]-c)); }
    if(std::isnan(mv.lo)) return false;
    double lo= std::isnan(mb[j].v.lo)? mv.lo : max(mv.lo, mb[j].v.lo);
    // the D evaluation used the double constant 2*sqrt(2); add a safety term covering its rounding: |H|<=1, error<=1e-15
    if(lo - 1e-12 < 0) return false;
  }
  return true;
}


// ======================= adaptive certificate (km6) =======================
// For a cell with centre c we take Q(p) = Q0 + K (p - c), an affine map of the shape parameters
// (Q0 ~ argmin_T g at c, K ~ dQ*/dp by finite differences).  For EVERY shape p the vectors
// u_i(p) = (Q(p)-V_i(p))/|Q(p)-V_i(p)| are exact unit vectors, so sum R_i(P) >= sum u_i.(P-V_i) on T and
// the certificate  m_j(p) = sum_{i!=j}(V_j-V_i).u_i - 2sqrt2 H_j >= 0 (all j)  proves the conjecture at p.
// Q0, K are just double constants defining the map; only the interval evaluation of m_j needs rigour.
static void shapeD(const double p[5],double V[4][3]){ double t[4][3]={{0,0,0},{1,0,0},{p[0],p[1],0},{p[2],p[3],p[4]}}; for(int i=0;i<4;i++)for(int k=0;k<3;k++)V[i][k]=t[i][k]; }
static inline double dot3(const double*a,const double*b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
struct Opt{ double Q[3]; int vtx; double uv[3]; double F; bool ok; };
static bool gsolve(int n,double A[6][7]){ // gaussian elimination, augmented, in place; solution in A[i][n]
  for(int c=0;c<n;c++){ int p=c; for(int r=c+1;r<n;r++) if(fabs(A[r][c])>fabs(A[p][c])) p=r;
    if(fabs(A[p][c])<1e-300) return false; if(p!=c) for(int k=0;k<=n;k++) swap(A[p][k],A[c][k]);
    for(int r=0;r<n;r++) if(r!=c){ double f=A[r][c]/A[c][c]; for(int k=c;k<=n;k++) A[r][k]-=f*A[c][k]; } }
  for(int r=0;r<n;r++) A[r][n]/=A[r][r]; return true;
}
static void solveQ(const double p[5],const double*start,Opt&o,double LAM){
  double V[4][3]; shapeD(p,V); double n[4][3],off[4],cv[3]={0,0,0};
  for(int j=0;j<4;j++){ const int*f=FACE[j]; double a[3],b[3],c[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k];b[k]=V[f[2]][k]-V[f[0]][k];}
    c[0]=a[1]*b[2]-a[2]*b[1];c[1]=a[2]*b[0]-a[0]*b[2];c[2]=a[0]*b[1]-a[1]*b[0]; double nn=sqrt(dot3(c,c));
    if(!(nn>0)){o.ok=false;return;} double t[3]; for(int k=0;k<3;k++){n[j][k]=c[k]/nn;t[k]=V[j][k]-V[f[0]][k];}
    if(dot3(n[j],t)<0) for(int k=0;k<3;k++) n[j][k]=-n[j][k];
    off[j]=dot3(n[j],V[f[0]]); for(int k=0;k<3;k++) cv[k]+=n[j][k]; }
  const double L=LAM;
  auto r=[&](const double*Q,int j){ return dot3(n[j],Q)-off[j]; };
  auto F=[&](const double*Q){ double s=0; for(int i=0;i<4;i++){ double d[3]={Q[0]-V[i][0],Q[1]-V[i][1],Q[2]-V[i][2]}; s+=sqrt(dot3(d,d)); }
    double D=0; for(int j=0;j<4;j++) D+=r(Q,j); return s-L*D; };
  double Q[3]; bool feas=false;
  if(start){ for(int k=0;k<3;k++)Q[k]=start[k]; feas=true; for(int j=0;j<4;j++) if(r(Q,j)<0) feas=false; }
  if(!feas) for(int k=0;k<3;k++){ Q[k]=0; for(int i=0;i<4;i++) Q[k]+=V[i][k]/4; }
  bool act[4]={0,0,0,0}; for(int j=0;j<4;j++) if(r(Q,j)<1e-13) act[j]=true;
  int vtx=-1;
  for(int it=0;it<200;it++){
    double G[3]={-L*cv[0],-L*cv[1],-L*cv[2]}, Hs[3][3]={{1e-14,0,0},{0,1e-14,0},{0,0,1e-14}};
    for(int i=0;i<4;i++){ double d[3]={Q[0]-V[i][0],Q[1]-V[i][1],Q[2]-V[i][2]}; double R=sqrt(dot3(d,d));
      if(R<1e-11){ vtx=i; break; }
      for(int k=0;k<3;k++){ G[k]+=d[k]/R; for(int l=0;l<3;l++) Hs[k][l]+=((k==l)-d[k]*d[l]/(R*R))/R; } }
    if(vtx>=0) break;
    int A[4],na=0; for(int j=0;j<4;j++) if(act[j]) A[na++]=j;
    if(na>=3){ // at a vertex of T: should have been caught; treat as vertex
      for(int i=0;i<4;i++){ bool on=true; for(int q=0;q<na;q++) if(A[q]==i) on=false; if(on){ vtx=i; } } break; }
    double M[6][7]={}; int N=3+na;
    for(int k=0;k<3;k++){ for(int l=0;l<3;l++) M[k][l]=Hs[k][l]; for(int q=0;q<na;q++) M[k][3+q]=-n[A[q]][k]; M[k][N]=-G[k]; }
    for(int q=0;q<na;q++){ for(int l=0;l<3;l++) M[3+q][l]=n[A[q]][l]; M[3+q][N]=0; }
    if(!gsolve(N,M)) break;
    double d[3]={M[0][N],M[1][N],M[2][N]};
    if(sqrt(dot3(d,d))<1e-15){ int worst=-1; double wl=-1e-13; for(int q=0;q<na;q++) if(M[3+q][N]<wl){wl=M[3+q][N];worst=A[q];}
      if(worst<0) break; act[worst]=false; continue; }
    double amax=1; int blk=-1;
    for(int j=0;j<4;j++) if(!act[j]){ double nd=dot3(n[j],d); if(nd<0){ double a=max(0.0,r(Q,j))/(-nd); if(a<amax){amax=a;blk=j;} } }
    double F0=F(Q), gd=dot3(G,d), a=amax, Qn[3];
    for(int ls=0;ls<60;ls++){ for(int k=0;k<3;k++) Qn[k]=Q[k]+a*d[k]; if(F(Qn)<=F0+1e-4*a*gd) break; a*=0.5; blk=-1; }
    for(int k=0;k<3;k++) Q[k]=Qn[k];
    if(blk>=0) act[blk]=true;
    if(a*sqrt(dot3(d,d))<1e-16 && blk<0){ // stalled: check multipliers
      int worst=-1; double wl=-1e-13; for(int q=0;q<na;q++) if(M[3+q][N]<wl){wl=M[3+q][N];worst=A[q];}
      if(worst<0) break; act[worst]=false; }
  }
  // compare with vertices (possible non-smooth minimum)
  double Fq = (vtx>=0)? 1e300 : F(Q);
  for(int i=0;i<4;i++){ double Fi=F(V[i]); if(Fi<Fq-1e-13){ Fq=Fi; vtx=i; } }
  o.vtx=vtx; o.ok=true;
  if(vtx>=0){ int i=vtx; for(int k=0;k<3;k++) Q[k]=V[i][k];
    double s[3]={-L*cv[0],-L*cv[1],-L*cv[2]};
    for(int k2=0;k2<4;k2++) if(k2!=i){ double d[3]={V[i][0]-V[k2][0],V[i][1]-V[k2][1],V[i][2]-V[k2][2]}; double R=sqrt(dot3(d,d)); for(int k=0;k<3;k++) s[k]+=d[k]/R; }
    double ns=sqrt(dot3(s,s)); double sc= ns>1-1e-9 ? (1-1e-9)/ns : 1.0; for(int k=0;k<3;k++) o.uv[k]=-s[k]*sc;
    // better: choose u_i (|u_i|<=1) maximizing min_{j!=i} margin_j(c) by projected supergradient ascent
    double H[4]; { double det=V[2][1]*V[3][2]; for(int j=0;j<4;j++){ const int*f=FACE[j]; double a[3],b[3],c[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k];b[k]=V[f[2]][k]-V[f[0]][k];}
      c[0]=a[1]*b[2]-a[2]*b[1];c[1]=a[2]*b[0]-a[0]*b[2];c[2]=a[0]*b[1]-a[1]*b[0]; H[j]=det/sqrt(dot3(c,c)); } }
    double aj[4],bj[4][3];
    for(int j=0;j<4;j++){ if(j==i) continue; aj[j]=-L*H[j]; for(int k=0;k<3;k++) bj[j][k]=V[j][k]-V[i][k];
      for(int k2=0;k2<4;k2++){ if(k2==j||k2==i) continue; double d[3]={V[i][0]-V[k2][0],V[i][1]-V[k2][1],V[i][2]-V[k2][2]}; double R=sqrt(dot3(d,d));
        double e[3]={V[j][0]-V[k2][0],V[j][1]-V[k2][1],V[j][2]-V[k2][2]}; aj[j]+=dot3(e,d)/R; } }
    auto val=[&](const double*u){ double m=1e300; for(int j=0;j<4;j++) if(j!=i) m=min(m,aj[j]+dot3(bj[j],u)); return m; };
    double u[3]={o.uv[0],o.uv[1],o.uv[2]}, best[3]={u[0],u[1],u[2]}, bv=val(u);
    for(int j=0;j<4;j++) if(j!=i){ double nb=sqrt(dot3(bj[j],bj[j])); double t[3]; for(int k=0;k<3;k++) t[k]=bj[j][k]/nb*(1-1e-9); double v=val(t); if(v>bv){bv=v; memcpy(best,t,sizeof t);} }
    memcpy(u,best,sizeof u);
    for(int it=0;it<300;it++){ int jm=-1; double m=1e300; for(int j=0;j<4;j++) if(j!=i){ double v=aj[j]+dot3(bj[j],u); if(v<m){m=v;jm=j;} }
      double eta=0.5/(1+it); for(int k=0;k<3;k++) u[k]+=eta*bj[jm][k]; double nu=sqrt(dot3(u,u)); if(nu>1-1e-9) for(int k=0;k<3;k++) u[k]*=(1-1e-9)/nu;
      double v=val(u); if(v>bv){bv=v; memcpy(best,u,sizeof u);} }
    memcpy(o.uv,best,sizeof best); }
  for(int k=0;k<3;k++) o.Q[k]=Q[k]; o.F=Fq;
}
static double ratioAt(const double p[5],const double Q[3]){ double V[4][3]; shapeD(p,V); double sR=0; for(int i=0;i<4;i++){ double d[3]={Q[0]-V[i][0],Q[1]-V[i][1],Q[2]-V[i][2]}; sR+=sqrt(dot3(d,d)); }
  double D=0; for(int j=0;j<4;j++){ const int*f=FACE[j]; double a[3],b[3],c[3],t[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k];b[k]=V[f[2]][k]-V[f[0]][k];t[k]=Q[k]-V[f[0]][k];}
    c[0]=a[1]*b[2]-a[2]*b[1];c[1]=a[2]*b[0]-a[0]*b[2];c[2]=a[0]*b[1]-a[1]*b[0]; D+=fabs(dot3(c,t))/sqrt(dot3(c,c)); }
  return D>0? sR/D : 1e300; }
static inline D dconstI(I a){ D r; r.v=a; for(int k=0;k<5;k++) r.d[k]=mk(0); return r; }
// margins with u_i(p) from affine Q(p); P: parameter intervals (box or centre point)
static bool marginsAdapt(const I P[5],const double c[5],const Opt&o,const double K[3][5],D m[4]){
  D x3=dvar(P[0],0),y3=dvar(P[1],1),x4=dvar(P[2],2),y4=dvar(P[3],3),z4=dvar(P[4],4),Z=dconst(0),O=dconst(1);
  D V[4][3]={{Z,Z,Z},{O,Z,Z},{x3,y3,Z},{x4,y4,z4}};
  D Qd[3];
  if(o.vtx>=0){ for(int k=0;k<3;k++) Qd[k]=V[o.vtx][k]; }
  else for(int k=0;k<3;k++){ D q=dconst(o.Q[k]); for(int l=0;l<5;l++){ D t=dvar(P[l]-mk(c[l]),l); q=q+dscale(t,K[k][l]); } Qd[k]=q; }
  D u[4][3];
  for(int i=0;i<4;i++){
    if(i==o.vtx){ for(int k=0;k<3;k++) u[i][k]=dconst(o.uv[k]); continue; }
    D a[3]; for(int k=0;k<3;k++) a[k]=Qd[k]-V[i][k];
    D nn=dsqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); if(!(nn.v.lo>0)) return false;
    for(int k=0;k<3;k++) u[i][k]=ddiv(a[k],nn); }
  D det=y3*z4;
  for(int j=0;j<4;j++){
    D Nn=dconst(0);
    for(int i=0;i<4;i++){ if(i==j) continue; for(int k=0;k<3;k++) Nn=Nn+(V[j][k]-V[i][k])*u[i][k]; }
    D H;
    if(j==3) H=z4;
    else { const int*f=FACE[j]; D a[3],b[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k]; b[k]=V[f[2]][k]-V[f[0]][k];}
      D c0=a[1]*b[2]-a[2]*b[1], c1=a[2]*b[0]-a[0]*b[2], c2=a[0]*b[1]-a[1]*b[0];
      D n=dsqrt(c0*c0+c1*c1+c2*c2); if(!(n.v.lo>0)) return false; H=ddiv(det,n); }
    m[j]=Nn-dconstI(S2)*H;
  }
  return true;
}
static long nAdaptTry=0; static double SMEAR[5];
static bool testAdapt1(const Box&b,Opt&oc,double LAM,const double*start){
  double c[5]; for(int k=0;k<5;k++) c[k]=0.5*(b.lo[k]+b.hi[k]);
  solveQ(c,start,oc,LAM); if(!oc.ok) return false;
  double K[3][5]={};
  if(oc.vtx<0) for(int l=0;l<5;l++){ double h=1e-7, pp[5],pm[5]; memcpy(pp,c,sizeof pp); memcpy(pm,c,sizeof pm); pp[l]+=h; pm[l]-=h;
      Opt a,bb; solveQ(pp,oc.Q,a,LAM); solveQ(pm,oc.Q,bb,LAM);
      if(a.ok&&bb.ok&&a.vtx<0&&bb.vtx<0) for(int k=0;k<3;k++) K[k][l]=(a.Q[k]-bb.Q[k])/(2*h); }
  I P[5],C[5]; for(int k=0;k<5;k++){ P[k]=mk(b.lo[k],b.hi[k]); C[k]=mk(c[k]); }
  D mb[4],mc[4];
  DON=false; bool okc=marginsAdapt(C,c,oc,K,mc); DON=true; if(!okc) return false;
  for(int j=0;j<4;j++) if(!(mc[j].v.lo>0)) return false;
  if(!marginsAdapt(P,c,oc,K,mb)) return false;
  double worst=1e300; for(int k=0;k<5;k++) SMEAR[k]=0;
  bool good=true;
  for(int j=0;j<4;j++){
    double lo=mb[j].v.lo;
    bool fin=true; for(int k=0;k<5;k++) if(!std::isfinite(mb[j].d[k].lo)||!std::isfinite(mb[j].d[k].hi)) fin=false;
    if(fin){ I mv=mc[j].v; for(int k=0;k<5;k++) mv=mv+mb[j].d[k]*mk(dn(b.lo[k]-c[k]),up(b.hi[k]-c[k]));
      if(!std::isnan(mv.lo)) lo=max(lo,mv.lo); }
    if(!(lo>0)){ good=false; if(lo<worst){ worst=lo;
        for(int k=0;k<5;k++){ double mg=max(fabs(mb[j].d[k].lo),fabs(mb[j].d[k].hi)); SMEAR[k]= std::isfinite(mg)? mg*(b.hi[k]-b.lo[k]) : 1e300*(b.hi[k]-b.lo[k]); } } }
  }
  return good;
}
static bool fixedU(const Box&b,const Geo&g,const Opt&o){
  if(!o.ok) return false;
  double c[5],V[4][3],u[4][3]; for(int k=0;k<5;k++) c[k]=0.5*(b.lo[k]+b.hi[k]); shapeD(c,V);
  for(int i=0;i<4;i++){ if(i==o.vtx){ for(int k=0;k<3;k++) u[i][k]=o.uv[k]; continue; }
    double d[3]={o.Q[0]-V[i][0],o.Q[1]-V[i][1],o.Q[2]-V[i][2]}; double n=sqrt(dot3(d,d)); if(!(n>1e-12)) return false;
    for(int k=0;k<3;k++) u[i][k]=d[k]/n*(1-1e-12); }
  return testCert(g,u)||testCertMVF(b,u);
}
static bool testAdapt(const Box&b,Opt&oc){
  nAdaptTry++;
  const double L0=2*sqrt(2.0);
  Geo g=geo(b);
  if(testAdapt1(b,oc,L0,b.hasU?b.Q:nullptr)) return true;
  if(!oc.ok) return false;
  if(fixedU(b,g,oc)) return true;
  // Dinkelbach: lambda* = min ratio; Q_{lambda*} gives margins proportional to H_j
  double c[5]; for(int k=0;k<5;k++) c[k]=0.5*(b.lo[k]+b.hi[k]);
  Opt o=oc; double lam=L0;
  for(int it=0;it<8;it++){ double nl= o.vtx>=0? ratioAt(c,o.Q) : ratioAt(c,o.Q); if(!(nl<1e3)) break; if(fabs(nl-lam)<1e-10){lam=nl;break;} lam=nl; solveQ(c,o.Q,o,lam); if(!o.ok) return false; }
  if(!(lam>L0+1e-9)) return false;
  double sm[5]; memcpy(sm,SMEAR,sizeof sm);
  Opt o2; double lm=L0+0.6*(lam-L0);
  if(testAdapt1(b,o2,lm,o.Q)){ oc=o2; return true; }
  if(fixedU(b,g,o)) return true;
  memcpy(SMEAR,sm,sizeof sm);
  return false;
}
static bool cheap(const Box&b){ Geo g=geo(b); return invalid(g)||flat(g)||testT(g)||testC(g)||testM(g); }
// ---------- branch and bound ----------
static long HB[8][40]; static FILE*DUMP=nullptr;
static void rec(int cat,const Box&b){ double w=0; for(int k=0;k<5;k++) w=max(w,b.hi[k]-b.lo[k]); int q=(int)floor(-log2(w)); if(q<0)q=0; if(q>39)q=39; HB[cat][q]++; if(DUMP && q>=9 && (rand()%50==0)){ fprintf(DUMP,"%d",cat); for(int k=0;k<5;k++) fprintf(DUMP," %.5f %.5f",b.lo[k],b.hi[k]); fprintf(DUMP,"\n"); } }
struct Stats{ long boxes=0,inv=0,fl=0,T=0,C=0,M=0,S=0,cert=0,fail=0,E2=0; double failVol=0,cvol=0; };
static double bvol(const Box&b){ double v=1; for(int k=0;k<5;k++) v*=b.hi[k]-b.lo[k]; return v; }
int main(int argc,char**argv){
  Box root; double R[5][2]={{0,1},{0,0.8660254038},{0,1},{-0.8660254038,0.8660254038},{0,0.8660254038}};
  for(int k=0;k<5;k++){root.lo[k]=R[k][0];root.hi[k]=R[k][1];}
  if(argc>=11) for(int k=0;k<5;k++){root.lo[k]=atof(argv[1+2*k]);root.hi[k]=atof(argv[2+2*k]);}
  double minw = argc>=12? atof(argv[11]) : 1e-4;
  long maxboxes = argc>=13? atol(argv[12]) : 2000000000L;
  vector<Box> st; Stats s; vector<Box> fails; double rootvol=bvol(root);
  st.push_back(root); if(getenv("KM_DUMP")) DUMP=fopen(getenv("KM_DUMP"),"w");
  while(!st.empty() && s.boxes<maxboxes){
    Box b=st.back(); st.pop_back(); s.boxes++;
    if(s.boxes%200000==0){ fprintf(stderr,"progress boxes %ld  done %.4f%%  fails %ld  stack %zu\n",s.boxes,100*s.cvol/rootvol,s.fail,st.size()); fflush(stderr);}
    Geo g=geo(b);
    if(invalid(g)){s.inv++; rec(0,b); s.cvol+=bvol(b); continue;}
    if(flat(g)){s.fl++; rec(1,b); s.cvol+=bvol(b); continue;}
    if(testT(g)){s.T++; rec(2,b); s.cvol+=bvol(b); continue;}
    if(testC(g)){s.C++; rec(3,b); s.cvol+=bvol(b); continue;}
    if(testM(g)){s.M++; rec(4,b); s.cvol+=bvol(b); continue;}
    if(testS(g)){s.S++; rec(5,b); s.cvol+=bvol(b); continue;}
    Opt oc; oc.ok=false;
    if(testAdapt(b,oc)){s.cert++; rec(6,b); s.cvol+=bvol(b); continue;}
    if(USE_ED2 && testED2(g)){s.E2++; rec(7,b); s.cvol+=bvol(b); continue;}
    double w=0; int kw=0; for(int k=0;k<5;k++) if(b.hi[k]-b.lo[k]>w){w=b.hi[k]-b.lo[k];kw=k;}
    if(w<minw){ s.fail++; fails.push_back(b); s.failVol+=bvol(b); continue; }
    double mid=0.5*(b.lo[kw]+b.hi[kw]);
    { // (1) flat slab: cut exactly at y3.hi*z4 = 6/6367
      double c=6.0/6367.0*(1-1e-6);
      if(b.lo[1]*b.lo[4] < c && b.hi[1]*b.hi[4] > c){
        double zc=c/b.hi[1], yc=c/b.hi[4];
        if(zc>b.lo[4]+0.05*(b.hi[4]-b.lo[4]) && zc<b.hi[4]-0.05*(b.hi[4]-b.lo[4]) && (b.hi[4]-b.lo[4])>=(b.hi[1]-b.lo[1])*0.25){ kw=4; mid=zc; }
        else if(yc>b.lo[1]+0.05*(b.hi[1]-b.lo[1]) && yc<b.hi[1]-0.05*(b.hi[1]-b.lo[1])){ kw=1; mid=yc; }
        goto dosplit; }
      // (2) lookahead: a dimension whose half is closed by a cheap test
      double bestv=0; int bk=-1;
      for(int k=0;k<5;k++){ if(b.hi[k]-b.lo[k]<w*0.125) continue; double m2=0.5*(b.lo[k]+b.hi[k]); Box c1=b,c2=b; c1.hi[k]=m2; c2.lo[k]=m2;
        double v=(cheap(c1)?1:0)+(cheap(c2)?1:0); v*= (b.hi[k]-b.lo[k]); if(v>bestv){bestv=v;bk=k;} }
      if(bk>=0){ kw=bk; mid=0.5*(b.lo[kw]+b.hi[kw]); goto dosplit; }
      // (3) smear of the failing adaptive margin
      if(oc.ok){ double bs=0; int sk=-1; for(int k=0;k<5;k++) if(SMEAR[k]>bs && b.hi[k]-b.lo[k]>w*0.0625){bs=SMEAR[k];sk=k;}
        if(sk>=0){ kw=sk; mid=0.5*(b.lo[kw]+b.hi[kw]); } }
    }
    dosplit:
    Box b1=b,b2=b; b1.hi[kw]=mid; b2.lo[kw]=mid;
    if(oc.ok && oc.vtx<0){ memcpy(b1.Q,oc.Q,sizeof oc.Q); memcpy(b2.Q,oc.Q,sizeof oc.Q); b1.hasU=b2.hasU=1; }
    st.push_back(b1); st.push_back(b2);
  }
  printf("done-volume %.6f of %.6f (%.4f%%)\n",s.cvol,rootvol,100*s.cvol/rootvol);
  printf("boxes %ld | invalid %ld flat %ld T %ld C %ld M %ld S %ld ED2 %ld cert %ld | FAIL %ld (vol %.3e) | unfinished stack %zu\n",
    s.boxes,s.inv,s.fl,s.T,s.C,s.M,s.S,s.E2,s.cert,s.fail,s.failVol,st.size());
  const char*nm[8]={"inv","flat","T","C","M","S","cert","ED2"}; for(int c=0;c<8;c++){ printf("%-5s",nm[c]); for(int q=0;q<20;q++) printf(" %ld",HB[c][q]); printf("\n"); }
  for(size_t i=0;i<min<size_t>(fails.size(),10);i++){ printf("fail box:"); for(int k=0;k<5;k++) printf(" [%.6f,%.6f]",fails[i].lo[k],fails[i].hi[k]); printf("\n"); }
  return 0;
}
