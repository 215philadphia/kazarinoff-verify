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
struct Box{ double lo[5],hi[5]; double u[4][3]; int hasU=0; double Q[3]; double beta[4]; int hasB=0; };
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
static inline D dconst(double a){ D r; r.v=mk(a); for(int k=0;k<5;k++) r.d[k]=mk(0); return r; }
static inline D dvar(I v,int k){ D r; r.v=v; for(int q=0;q<5;q++) r.d[q]=mk(q==k?1:0); return r; }
static inline D operator+(const D&a,const D&b){ D r; r.v=a.v+b.v; for(int k=0;k<5;k++) r.d[k]=a.d[k]+b.d[k]; return r; }
static inline D operator-(const D&a,const D&b){ D r; r.v=a.v-b.v; for(int k=0;k<5;k++) r.d[k]=a.d[k]-b.d[k]; return r; }
static inline D operator*(const D&a,const D&b){ D r; r.v=a.v*b.v; for(int k=0;k<5;k++) r.d[k]=a.d[k]*b.v+a.v*b.d[k]; return r; }
static inline D dscale(const D&a,double c){ D r; r.v=a.v*mk(c); for(int k=0;k<5;k++) r.d[k]=a.d[k]*mk(c); return r; }
static inline D dsqrt(const D&a){ D r; r.v=isqrt(a.v); I den=r.v*mk(2.0); for(int k=0;k<5;k++) r.d[k]= den.lo>0? divpos(a.d[k],den) : mk(-INFINITY,INFINITY); return r; }
static inline D ddiv(const D&a,const D&b){ // b.v.lo>0
  D r; r.v=divpos(a.v,b.v); I b2=b.v*b.v; for(int k=0;k<5;k++) r.d[k]= divpos(a.d[k]*b.v - a.v*b.d[k], b2); return r; }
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


// ---------- Kazarinoff certificate (u_i = (O-V_i)/R, O circumcenter): need sum_{i!=j}|V_iV_j|^2 >= 4 sqrt2 R H_j for all j ----------
// O = (1/2, Oy, Oz), Oy=(x3^2+y3^2-x3)/(2y3), Oz=(x4^2+y4^2+z4^2-x4-2 y4 Oy)/(2 z4), R^2 = 1/4+Oy^2+Oz^2.
static void kazD(const I p[5],D m[4],bool&ok){
  ok=true;
  D x3=dvar(p[0],0),y3=dvar(p[1],1),x4=dvar(p[2],2),y4=dvar(p[3],3),z4=dvar(p[4],4),Z=dconst(0),O=dconst(1);
  if(!(y3.v.lo>0) || !(z4.v.lo>0)){ ok=false; return; }
  D Oy=ddiv(x3*x3+y3*y3-x3, dscale(y3,2.0));
  D Oz=ddiv(x4*x4+y4*y4+z4*z4-x4-dscale(y4*Oy,2.0), dscale(z4,2.0));
  D R=dsqrt(dconst(0.25)+Oy*Oy+Oz*Oz);
  D V[4][3]={{Z,Z,Z},{O,Z,Z},{x3,y3,Z},{x4,y4,z4}};
  D det=y3*z4;
  for(int j=0;j<4;j++){
    D S=dconst(0); for(int i=0;i<4;i++){ if(i==j) continue; for(int k=0;k<3;k++){ D d=V[j][k]-V[i][k]; S=S+d*d; } }
    D H;
    if(j==3) H=z4;
    else { const int*f=FACE[j]; D a[3],b[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k]; b[k]=V[f[2]][k]-V[f[0]][k];}
      D c0=a[1]*b[2]-a[2]*b[1], c1=a[2]*b[0]-a[0]*b[2], c2=a[0]*b[1]-a[1]*b[0];
      D n=dsqrt(c0*c0+c1*c1+c2*c2);
      if(!(n.v.lo>0)){ ok=false; return; }
      H=ddiv(det,n); }
    m[j]=S-dscale(R*H,4*sqrt(2.0));
  }
}
static bool testKaz(const Box&b){
  I P[5],C[5]; for(int k=0;k<5;k++){ P[k]=mk(b.lo[k],b.hi[k]); C[k]=mk(0.5*(b.lo[k]+b.hi[k])); }
  D mb[4],mc[4]; bool ok1,ok2; kazD(P,mb,ok1); if(!ok1) return false; kazD(C,mc,ok2); if(!ok2) return false;
  for(int j=0;j<4;j++){
    if(!std::isfinite(mc[j].v.lo)) return false;
    for(int k=0;k<5;k++) if(!std::isfinite(mb[j].d[k].lo)||!std::isfinite(mb[j].d[k].hi)) return false;
    I mv=mc[j].v; for(int k=0;k<5;k++){ double c=0.5*(b.lo[k]+b.hi[k]); mv=mv+mb[j].d[k]*mk(dn(b.lo[k]-c),up(b.hi[k]-c)); }
    double lo = std::isnan(mb[j].v.lo)? mv.lo : max(mv.lo,mb[j].v.lo);
    if(!(lo - 1e-12 >= 0)) return false;   // 1e-12 covers rounding of the double constant 4*sqrt(2) (R*H<=1)
  }
  return true;
}


static void shapeD(const double p[5],double V[4][3]);
// ---------- anchored certificate: Q(p)=sum_k beta_k V_k(p), u_i = (Q-V_i)/|Q-V_i| (exact unit vectors) ----------
static void anchD(const I p[5],const double beta[4],D m[4],bool&ok){
  ok=true;
  D x3=dvar(p[0],0),y3=dvar(p[1],1),x4=dvar(p[2],2),y4=dvar(p[3],3),z4=dvar(p[4],4),Z=dconst(0),O=dconst(1);
  D V[4][3]={{Z,Z,Z},{O,Z,Z},{x3,y3,Z},{x4,y4,z4}};
  D Q[3]; for(int k=0;k<3;k++){ Q[k]=dconst(0); for(int i=0;i<4;i++) Q[k]=Q[k]+dscale(V[i][k],beta[i]); }
  D U[4][3];
  for(int i=0;i<4;i++){ D d[3]; for(int k=0;k<3;k++) d[k]=Q[k]-V[i][k];
    D n=dsqrt(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]); if(!(n.v.lo>0)){ ok=false; return; }
    for(int k=0;k<3;k++) U[i][k]=ddiv(d[k],n); }
  D det=y3*z4;
  for(int j=0;j<4;j++){
    D N=dconst(0); for(int i=0;i<4;i++){ if(i==j) continue; for(int k=0;k<3;k++) N=N+(V[j][k]-V[i][k])*U[i][k]; }
    D H;
    if(j==3) H=z4;
    else { const int*f=FACE[j]; D a[3],b[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k]; b[k]=V[f[2]][k]-V[f[0]][k];}
      D c0=a[1]*b[2]-a[2]*b[1], c1=a[2]*b[0]-a[0]*b[2], c2=a[0]*b[1]-a[1]*b[0];
      D n=dsqrt(c0*c0+c1*c1+c2*c2); if(!(n.v.lo>0)){ ok=false; return; }
      H=ddiv(det,n); }
    m[j]=N-dscale(H,2*sqrt(2.0));
  }
}
static bool testAnch(const Box&b,const double beta[4]){
  I P[5],C[5]; for(int k=0;k<5;k++){ P[k]=mk(b.lo[k],b.hi[k]); C[k]=mk(0.5*(b.lo[k]+b.hi[k])); }
  D mb[4],mc[4]; bool ok1,ok2; anchD(P,beta,mb,ok1); if(!ok1) return false; anchD(C,beta,mc,ok2); if(!ok2) return false;
  for(int j=0;j<4;j++){
    if(!std::isfinite(mc[j].v.lo)) return false;
    for(int k=0;k<5;k++) if(!std::isfinite(mb[j].d[k].lo)||!std::isfinite(mb[j].d[k].hi)) return false;
    I mv=mc[j].v; for(int k=0;k<5;k++){ double c=0.5*(b.lo[k]+b.hi[k]); mv=mv+mb[j].d[k]*mk(dn(b.lo[k]-c),up(b.hi[k]-c)); }
    double lo = std::isnan(mb[j].v.lo)? mv.lo : max(mv.lo,mb[j].v.lo);
    if(!(lo - 1e-12 >= 0)) return false;
  }
  return true;
}
static void baryOf(const double p[5],const double Q[3],double beta[4]){ // Q = sum beta_k V_k, sum beta = 1
  double V[4][3]; shapeD(p,V);
  // solve [V2-V1 V3-V1 V4-V1] t = Q - V1 (V1=0): triangular since V2=(1,0,0),V3=(x3,y3,0),V4=(x4,y4,z4)
  double t3 = Q[2]/V[3][2]; double t2=(Q[1]-t3*V[3][1])/V[2][1]; double t1=Q[0]-t2*V[2][0]-t3*V[3][0];
  beta[1]=t1; beta[2]=t2; beta[3]=t3; beta[0]=1-t1-t2-t3;
}

// ---------- double-precision search for good u at a shape (maximize min_j C_j over a point Q) ----------
static void shapeD(const double p[5],double V[4][3]){ double t[4][3]={{0,0,0},{1,0,0},{p[0],p[1],0},{p[2],p[3],p[4]}}; for(int i=0;i<4;i++)for(int k=0;k<3;k++)V[i][k]=t[i][k]; }
static void heightsD(double V[4][3],double H[4]){
  double det=V[2][1]*V[3][2];
  for(int i=0;i<4;i++){ const int*f=FACE[i]; double a[3],b[3],c[3]; for(int k=0;k<3;k++){a[k]=V[f[1]][k]-V[f[0]][k];b[k]=V[f[2]][k]-V[f[0]][k];}
    c[0]=a[1]*b[2]-a[2]*b[1];c[1]=a[2]*b[0]-a[0]*b[2];c[2]=a[0]*b[1]-a[1]*b[0]; H[i]=det/sqrt(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]); }
}
static double certval(double V[4][3],double H[4],const double Q[3],double u[4][3]){
  for(int i=0;i<4;i++){ double d[3],n=0; for(int k=0;k<3;k++){d[k]=Q[k]-V[i][k];n+=d[k]*d[k];} n=sqrt(n);
    for(int k=0;k<3;k++) u[i][k]= n>1e-15? d[k]/n*(1-1e-12):0; }
  double mn=1e300;
  for(int j=0;j<4;j++){ double N=0; for(int i=0;i<4;i++){ if(i==j)continue; for(int k=0;k<3;k++) N+=(V[j][k]-V[i][k])*u[i][k]; } mn=min(mn,N/H[j]); }
  return mn;
}
static double findU(const double p[5],double ubest[4][3],double Qbest[3],const double*warm){
  double V[4][3],H[4]; shapeD(p,V); heightsD(V,H);
  vector<array<double,3>> starts;
  if(warm){ starts.push_back({warm[0],warm[1],warm[2]}); }
  else {
  array<double,3> cen={0,0,0}; for(int i=0;i<4;i++)for(int k=0;k<3;k++)cen[k]+=V[i][k]/4; starts.push_back(cen);
  for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){ array<double,3> m; for(int k=0;k<3;k++)m[k]=(V[i][k]+V[j][k])/2; starts.push_back(m);}
  for(int i=0;i<4;i++){ array<double,3> m; for(int k=0;k<3;k++)m[k]=0.9*V[i][k]+0.1*cen[k]; starts.push_back(m);}
  for(int f=0;f<4;f++){ array<double,3> m={0,0,0}; for(int t=0;t<3;t++)for(int k=0;k<3;k++)m[k]+=V[FACE[f][t]][k]/3; starts.push_back(m);}
  }
  double best=-1e300, u[4][3];
  for(auto s:starts){ // Nelder-Mead in 3D, maximize certval
    double X[4][3],F[4]; double sc=0.05;
    for(int v=0;v<4;v++){ for(int k=0;k<3;k++) X[v][k]=s[k]+(v==k+1?sc:0); F[v]=certval(V,H,X[v],u); }
    for(int it=0;it<NMIT;it++){
      int o[4]={0,1,2,3}; sort(o,o+4,[&](int a,int b){return F[a]>F[b];});
      double c[3]={0,0,0}; for(int v=0;v<3;v++)for(int k=0;k<3;k++)c[k]+=X[o[v]][k]/3;
      int w=o[3]; double xr[3]; for(int k=0;k<3;k++) xr[k]=c[k]+(c[k]-X[w][k]); double fr=certval(V,H,xr,u);
      if(fr>F[o[0]]){ double xe[3]; for(int k=0;k<3;k++) xe[k]=c[k]+2*(c[k]-X[w][k]); double fe=certval(V,H,xe,u);
        if(fe>fr){for(int k=0;k<3;k++)X[w][k]=xe[k];F[w]=fe;} else {for(int k=0;k<3;k++)X[w][k]=xr[k];F[w]=fr;} }
      else if(fr>F[o[2]]){ for(int k=0;k<3;k++)X[w][k]=xr[k]; F[w]=fr; }
      else { double xc[3]; for(int k=0;k<3;k++) xc[k]=c[k]+0.5*(X[w][k]-c[k]); double fc=certval(V,H,xc,u);
        if(fc>F[w]){for(int k=0;k<3;k++)X[w][k]=xc[k];F[w]=fc;}
        else { for(int v=1;v<4;v++){ for(int k=0;k<3;k++) X[o[v]][k]=X[o[0]][k]+0.5*(X[o[v]][k]-X[o[0]][k]); F[o[v]]=certval(V,H,X[o[v]],u);} } }
    }
    for(int v=0;v<4;v++) if(F[v]>best){ best=F[v]; certval(V,H,X[v],ubest); for(int k=0;k<3;k++)Qbest[k]=X[v][k]; }
  }
  return best;
}
// ---------- branch and bound ----------
struct Stats{ long boxes=0,inv=0,fl=0,T=0,C=0,M=0,S=0,cert=0,fail=0,E2=0,K=0,A=0; double failVol=0,cvol=0; };
static double bvol(const Box&b){ double v=1; for(int k=0;k<5;k++) v*=b.hi[k]-b.lo[k]; return v; }
int main(int argc,char**argv){
  Box root; double R[5][2]={{0,1},{0,0.8660254038},{0,1},{-0.8660254038,0.8660254038},{0,0.8660254038}};
  for(int k=0;k<5;k++){root.lo[k]=R[k][0];root.hi[k]=R[k][1];}
  // optional sub-box from argv: 10 numbers
  if(argc>=11) for(int k=0;k<5;k++){root.lo[k]=atof(argv[1+2*k]);root.hi[k]=atof(argv[2+2*k]);}
  double minw = argc>=12? atof(argv[11]) : 1e-3;
  long maxboxes = argc>=13? atol(argv[12]) : 2000000000L;
  vector<Box> st; Stats s; vector<Box> fails; double rootvol=bvol(root);
  const char* ck = getenv("KM_RESUME");
  if(ck){ FILE*f=fopen(ck,"rb"); size_t n; fread(&n,sizeof n,1,f); st.resize(n); fread(st.data(),sizeof(Box),n,f); fread(&s,sizeof s,1,f); fclose(f);
          fprintf(stderr,"resumed %zu boxes\n",n); } else st.push_back(root);
  long segstart=s.boxes;
  while(!st.empty() && s.boxes-segstart<maxboxes){
    Box b=st.back(); st.pop_back(); s.boxes++;
    if(s.boxes%500000==0){ fprintf(stderr,"progress boxes %ld  done-volume %.6f of %.6f (%.3f%%)  fails %ld  stack %zu\n",s.boxes,s.cvol,rootvol,100*s.cvol/rootvol,s.fail,st.size()); fflush(stderr);}
    Geo g=geo(b);
    if(invalid(g)){s.inv++; s.cvol+=bvol(b); continue;}
    if(flat(g)){s.fl++; s.cvol+=bvol(b); continue;}
    if(testT(g)){s.T++; s.cvol+=bvol(b); continue;}
    if(testC(g)){s.C++; s.cvol+=bvol(b); continue;}
    if(testM(g)){s.M++; s.cvol+=bvol(b); continue;}
    if(testS(g)){s.S++; s.cvol+=bvol(b); continue;}
    if(testKaz(b)){s.K++; s.cvol+=bvol(b); continue;}
    if(USE_ED2 && testED2(g)){s.E2++; s.cvol+=bvol(b); continue;}
    double mid[5]; for(int k=0;k<5;k++) mid[k]=0.5*(b.lo[k]+b.hi[k]);
    double w=0; int kw=0; for(int k=0;k<5;k++) if(b.hi[k]-b.lo[k]>w){w=b.hi[k]-b.lo[k];kw=k;}
    if(w<0.25){
      if(b.hasB && testAnch(b,b.beta)){s.A++; s.cvol+=bvol(b); continue;}
      if(b.hasU && (testCert(g,b.u)||testCertMVF(b,b.u))){s.cert++; s.cvol+=bvol(b); continue;}
      double V[4][3],H[4]; shapeD(mid,V); heightsD(V,H);
      if(V[2][1]*V[3][2]>0){ double u[4][3],Q[3]; double val=-1;
        if(b.hasU){ val=findU(mid,u,Q,b.Q); }
        double u2[4][3],Q2[3]; if(val<=2*sqrt(2.0)){ double val2=findU(mid,u2,Q2,nullptr);
          if(val2>val){ val=val2; memcpy(u,u2,sizeof u); memcpy(Q,Q2,sizeof Q); } }
        if(val>2*sqrt(2.0)){
          double beta[4]; baryOf(mid,Q,beta);
          if(testAnch(b,beta)){s.A++; s.cvol+=bvol(b); continue;}
          if(testCert(g,u)||testCertMVF(b,u)){s.cert++; s.cvol+=bvol(b); continue;}
          memcpy(b.u,u,sizeof u); memcpy(b.Q,Q,sizeof Q); b.hasU=1; memcpy(b.beta,beta,sizeof beta); b.hasB=1; } }
    }
    if(w<minw){ s.fail++; fails.push_back(b); double v=1; for(int k=0;k<5;k++) v*=b.hi[k]-b.lo[k]; s.failVol+=v; continue; }
    Box b1=b,b2=b; b1.hi[kw]=mid[kw]; b2.lo[kw]=mid[kw]; st.push_back(b1); st.push_back(b2);
  }
  if(!st.empty()){ const char* out=getenv("KM_CKPT"); if(out){ FILE*f=fopen(out,"wb"); size_t n=st.size(); fwrite(&n,sizeof n,1,f); fwrite(st.data(),sizeof(Box),n,f); fwrite(&s,sizeof s,1,f); fclose(f);} }
  printf("done-volume %.6f of %.6f (%.4f%%)\n",s.cvol,rootvol,100*s.cvol/rootvol);
  printf("boxes %ld | invalid %ld flat %ld T %ld C %ld M %ld S %ld K %ld ED2 %ld anch %ld cert %ld | FAIL %ld (vol %.3e) | unfinished stack %zu\n",
    s.boxes,s.inv,s.fl,s.T,s.C,s.M,s.S,s.K,s.E2,s.A,s.cert,s.fail,s.failVol,st.size());
  for(size_t i=0;i<min<size_t>(fails.size(),10);i++){ printf("fail box:"); for(int k=0;k<5;k++) printf(" [%.6f,%.6f]",fails[i].lo[k],fails[i].hi[k]); printf("\n"); }
  return 0;
}
