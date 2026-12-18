// Closed-interval certificate of a correlational root branch.
// Interval operators and GL64 grid adapted from rs_root.cpp of the Gaussian
// paper's repository (version 1.0). See LICENSE for the MIT terms.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <omp.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
#include <map>
#include <utility>
#include <cfloat>
#include <cfenv>
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#else
// Minimal declarations for the stock 64-bit Linux MPFR 4 ABI if only the
// shared runtime is installed. Prefer the official header when available.
static_assert(sizeof(long)==8 && sizeof(void*)==8);
extern "C" {
struct mpfr_data { long prec; int sign; long exponent; unsigned long *limbs; };
using mpfr_ptr=mpfr_data*;
using mpfr_srcptr=const mpfr_data*;
using mpfr_t=mpfr_data[1];
enum mpfr_rnd_t {MPFR_RNDN=0,MPFR_RNDZ=1,MPFR_RNDU=2,MPFR_RNDD=3};
void mpfr_init2(mpfr_ptr,long);
void mpfr_clear(mpfr_ptr);
int mpfr_set_d(mpfr_ptr,double,mpfr_rnd_t);
double mpfr_get_d(mpfr_srcptr,mpfr_rnd_t);
int mpfr_log(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_exp(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_erfc(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_sqrt(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_const_pi(mpfr_ptr,mpfr_rnd_t);
const char *mpfr_get_version();
}
#endif
#ifdef __FAST_MATH__
#error "Do not use fast math."
#endif
static_assert(std::numeric_limits<double>::is_iec559 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
void numbered_check(int line,bool ok){if(!ok){std::fprintf(stderr,"FAILED %d\n",line);std::abort();}}
#define check(ok) numbered_check(__LINE__,(ok))
double up(double x){
 std::uint64_t t;
 if(x==0.)return std::numeric_limits<double>::denorm_min();
 std::memcpy(&t,&x,8); t+=1-((t>>63)<<1); std::memcpy(&x,&t,8); return x;
}
double down(double x){return -up(-x);}
struct I{
 double l,h;
 I():l(0),h(0){}
 I(int i):l(i),h(i){}
 I(double a,double b):l(a),h(b){check(std::isfinite(a)&&std::isfinite(b)&&a<=b);}
};
I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
 double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
 return {down(std::min({x,y,z,w})),up(std::max({x,y,z,w}))};
}
I operator/(I a,I b){check(b.l>0);return a*I(down(1/b.h),up(1/b.l));}
I sq(I a){return a*a;}
I Q(int a,int b){return I(a)/b;}
struct MP {
 mpfr_t x;
 MP(){mpfr_init2(x,96);}
 ~MP(){mpfr_clear(x);}
 double get(double v,mpfr_rnd_t r,int(*fn)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t)){
  check(mpfr_set_d(x,v,MPFR_RNDN)==0); fn(x,x,r);return mpfr_get_d(x,r);
 }
 I pi(){
  mpfr_const_pi(x,MPFR_RNDD);double lo=mpfr_get_d(x,MPFR_RNDD);
  mpfr_const_pi(x,MPFR_RNDU);return {lo,mpfr_get_d(x,MPFR_RNDU)};
 }
};
thread_local MP mp;
I ex(I x){return {mp.get(x.l,MPFR_RNDD,mpfr_exp),mp.get(x.h,MPFR_RNDU,mpfr_exp)};}
I ln(I x){check(x.l>0);return {mp.get(x.l,MPFR_RNDD,mpfr_log),mp.get(x.h,MPFR_RNDU,mpfr_log)};}
I rt(I x){check(x.l>0);return {mp.get(x.l,MPFR_RNDD,mpfr_sqrt),mp.get(x.h,MPFR_RNDU,mpfr_sqrt)};}
const I pi=mp.pi(),root2=rt(2),norm=rt(2*pi),r0=pi/2,b=rt(2/pi);
I Phi(I x){I a=-x/root2;return I(mp.get(a.h,MPFR_RNDD,mpfr_erfc),mp.get(a.l,MPFR_RNDU,mpfr_erfc))/2;}
I phi(I x){return ex(-sq(x)/2)/norm;}
// Site stationarity, existence, and stability. See the accompanying proof.
#include "gl.hpp"
#include <array>
I exact(double a){return I(a,a);}
I pm(double a){return I(-a,a);}
double mag(I a){return std::max(-a.l,a.h);}
void print(const char*label,I x){std::printf("%s [%.17g, %.17g]\n",label,x.l,x.h);}
using V=std::array<I,6>;
using Mat=std::array<V,6>;
struct Jet{
 I f; V d{};
 Jet(){}
 Jet(int k):f(k){}
 Jet(I f_):f(f_){}
};
Jet operator+(Jet a,const Jet& b){a.f=a.f+b.f;for(int i=0;i<6;++i)a.d[i]=a.d[i]+b.d[i];return a;}
Jet operator-(Jet a,const Jet& b){a.f=a.f-b.f;for(int i=0;i<6;++i)a.d[i]=a.d[i]-b.d[i];return a;}
Jet operator*(Jet a,const Jet& b){for(int i=0;i<6;++i)a.d[i]=a.d[i]*b.f+a.f*b.d[i];a.f=a.f*b.f;return a;}
Jet operator/(Jet a,const Jet& b){a.f=a.f/b.f;for(int i=0;i<6;++i)a.d[i]=(a.d[i]-a.f*b.d[i])/b.f;return a;}
Jet root(Jet a){a.f=rt(a.f);for(auto& d:a.d)d=d/(2*a.f);return a;}
Jet logj(Jet a){for(auto& d:a.d)d=d/a.f;a.f=ln(a.f);return a;}
using Pack=std::array<I,51>;
using JV=std::array<Jet,6>;
using IT=std::array<I,3>;
using Mat7=std::array<V,7>;
struct Output {JV F;IT M;};
double mid(I a){return (a.l+a.h)/2;}
I sqr(I a){I t=a*a;return {std::max(0.,t.l),t.h};}
struct Node {I f,u,x,w,gg;};
std::vector<Node> grid(std::vector<int> edges,I alpha,I shift,I tag){
 std::vector<Node> nodes;
 for(size_t j=1;j<edges.size();j++){
  I m=Q(edges[j-1]+edges[j],200), h=Q(edges[j]-edges[j-1],200);
  I x=m+Q(53,45)*h, y=Q(28,45)*h;
  I sy=y*alpha;
  // ellipse parameter 9/5. Check y0=axis imaginary radius, m_0=positive ray mean bound.
  I um=shift+alpha*x;
  I mu=I(1)+exact(std::max(0.,um.h));
  if(!(sy.h<.88 && (sy*mu).h<1.96)){
    printf("ellipse violation %d to %d y=%.6f my=%.6f\n",edges[j-1],edges[j],sy.h,(sy*mu).h);check(false);
  }
  for(auto g:glrule(64)){
   I x=m+h*g.x,u=alpha*x+shift,f=norm*ex(sq(u)/2)*Phi(u);
   I g0=1+u*f;
   nodes.push_back({f,u,x,h*g.w*phi(x)*ex(-sq(tag*x)/2),g0});
  }
 }
 return nodes;
}
struct Sums{
 Pack sums[13]{};
 void include(int j,Pack& a){
   int k=0;
   while(j&1){for(int h=0;h<51;h++)a[h]=a[h]+sums[k][h];j>>=1;++k;}
   sums[k]=a;
 }
 Pack finish(int j){
  Pack a{};
  for(int k=0;j!=0;++k,j>>=1)if(j&1)for(int h=0;h<51;h++)a[h]=a[h]+sums[k][h];
  return a;
 }
};
I exp_table[4801];
I quickexp(I x){
 static const I c[11]={1,1,Q(1,2),Q(1,6),Q(1,24),Q(1,120),Q(1,720),Q(1,5040),Q(1,40320),Q(1,362880),Q(1,3628800)};
 check(mag(x)<=600);
 int k=int(std::round(4*x.l));x=x-exact(.25*k);check(mag(x)<.126);
 I y=c[10];for(int i=9;i>=0;--i)y=y*x+c[i];return exp_table[k+2400]*(y+pm(2.e-17));
}
Output evaluate(V point,I correlation){
 JV x;
 for(int i=0;i<6;i++){x[i].f=point[i];x[i].d[i]=1;}
 auto [s,t,v,lam,chi,eta]=x;
 Jet r(correlation), th=r*chi, p=lam*(1+s*s-t*t)-th*(chi+2*eta), mu=lam*t*t;
 Jet L=root(lam+th*th), delta=th/L, w=root(p)/L;
 Jet a0=delta*v,a1=(th*s-r*eta/s)/L,a2=root(mu-(r*eta/s)*(r*eta/s))/L;
 Jet alpha=a1/a2;
 check(mag(a0.f)<.55&&a2.f.l>.30&&a2.f.h<.43&&mag(alpha.f)<2.1);
 check(s.f.l>.54&&s.f.h<.94&&v.f.l>.64&&v.f.h<1.2);
 check(mag(delta.f)<.75&&L.f.l>.47&&L.f.h<.6&&p.f.l>.28&&p.f.h<.36);
 check(t.f.l>0&&t.f.h<.56&&mu.f.l>.03&&lam.f.l>.11);
 I beta=rt(1+sq(alpha.f));check((a2.f*beta).h<.83);
 bool full=correlation.h<-.45;
 auto us=full?grid({-1000,-700,-400,-100,100,300,450,575,685,780,860,935,1000},a2.f*beta,a0.f,alpha.f):grid({-1000,-600,-200,100,300,470,610,730,830,920,1000},a2.f*beta,a0.f,alpha.f);
 auto ys=full?grid({-1000,-725,-450,-175,0,180,310,420,515,600,675,745,810,870,925,975,1000},s.f,v.f,alpha.f):grid({-1000,-650,-300,-50,150,300,425,535,635,720,800,875,940,1000},s.f,v.f,alpha.f);
 Sums outer;
 for(int i=0;i<int(us.size());i++){
   Node node=us[i]; I A=node.u,fa=w.f*node.f,ga=w.f*node.gg, d=delta.f;
   Sums inner;
   for(int j=0;j<int(ys.size());j++){
    Node yy=ys[j];
    I B=yy.u,y=yy.x,xx=beta*node.x-alpha.f*y,fb=yy.f,gb=yy.gg;
    I den=1/(fa+fb),P=fa*den,a=ga*den,b=gb*den;
    I E=B-b-d*a,Va=P+A*a-a*a,R=a*b-d*Va;
    Pack values={a*a,E*E,b+d*a,P,R,a*E};
    I wt=node.w*yy.w*beta*quickexp(beta*alpha.f*node.x*y);
    I dp=P*(1-P),da=a*(1-P),db=-b*P,de=-db-d*da,dva=dp+(A-2*a)*da;
    V dw={2*a*da,2*E*de,-de,dp,da*b+a*db-d*dva,da*E+a*de};
    V dd={0,-2*E*a,a,0,-Va,-a*a};
    I ux=xx/a2.f,uy=(y-alpha.f*xx)/s.f;
    I scores[5]={ux,ux*y,(xx*xx-1)/a2.f,uy,uy*y-1/s.f};
    for(int k=0;k<6;k++){
     values[k]=values[k]*wt;
     for(int m=0;m<5;++m)values[6+6*m+k]=scores[m]*values[k];
     values[36+k]=dw[k]*wt;values[42+k]=dd[k]*wt;
    }
    I Vb=1-P+B*b-b*b;
    I py=Vb-2*d*a*b+d*d*Va-1;
    values[48]=py*py*wt; values[49]=Va*Va*wt; values[50]=R*R*wt;
    inner.include(j,values);
   }
   Pack sum=inner.finish(ys.size());
   outer.include(i,sum);
 }
 Pack M=outer.finish(us.size());
 for(int k=0;k<51;k++)M[k]=M[k]+pm(k<6?1e-15:1e-12);
 JV obs;
 std::array<Jet,7> args={a0,a1,a2,v,s,logj(w),delta};
 for(int i=0;i<6;i++){
  obs[i].f=M[i];
  for(int j=0;j<6;j++)for(int k=0;k<7;k++)obs[i].d[j]=obs[i].d[j]+M[6+6*k+i]*args[k].d[j];
 }
 return {{obs[0]-L*L*s*s,obs[1]-mu,obs[2]-v,p-obs[3],L*chi-obs[4],L*eta-obs[5]}, {M[48],M[49],M[50]}};
}
Mat approximate_inverse(const JV& F){
 double a[6][12]{};
 for(int i=0;i<6;i++){
   for(int j=0;j<6;j++)a[i][j]=(F[i].d[j].l+F[i].d[j].h)/2;
   a[i][i+6]=1.;
 }
 for(int i=0;i<6;i++){
  int piv=i;
  for(int k=i+1;k<6;k++)if(std::abs(a[k][i])>std::abs(a[piv][i]))piv=k;
  for(int k=0;k<12;k++)std::swap(a[i][k],a[piv][k]);
  double p=a[i][i];check(std::abs(p)>1e-12);
  for(auto& e:a[i])e/=p;
  for(int k=0;k<6;k++)if(k!=i){
    double b=a[k][i];for(int j=0;j<12;j++)a[k][j]-=a[i][j]*b;
  }
 }
 Mat C;
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)C[i][j]=exact(a[i][j+6]);
 return C;
}
void setup(){
 std::setbuf(stdout,nullptr);check(std::fegetround()==FE_TONEAREST);
 for(int i=-2400;i<=2400;i++)exp_table[i+2400]=ex(Q(i,4));
}
extern "C" int mpfr_cos(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
const int N=24;
I T[N][N];
void init(){
 setup();
 for(int i=0;i<N;i++)for(int k=0;k<N;k++){
  int j=((2*N-1-2*i)*k)%(4*N);
  if(j>2*N)j=4*N-j;
  I a=pi*Q(j,2*N);
  T[i][k]=j==0?I(1):j==2*N?I(-1):I(mp.get(a.h,MPFR_RNDD,mpfr_cos),mp.get(a.l,MPFR_RNDU,mpfr_cos));
 }
}
struct Patch {int lo,hi;V points[N]; Output outs[N];};
std::vector<Patch> ps;
void readpoints(){
 FILE*f=fopen("all.dat","r");check(f);
 for(;;){Patch p;int r=fscanf(f,"%d%d",&p.lo,&p.hi);if(r==EOF) break;
  check(r==2&&p.lo<p.hi&&((ps.empty()&&p.lo==-600)||(!ps.empty()&&p.lo==ps.back().hi)));
  for(auto& x:p.points)for(I& a:x){double b;check(fscanf(f,"%la",&b)==1&&std::isfinite(b));a=exact(b);}
  ps.push_back(p);
 }
 fclose(f);check(!ps.empty()&&ps.back().hi==1000);
}
void doobs(){

 for(auto& p:ps){
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<N;i++){
    I r=Q(p.lo+p.hi,2000)+Q(p.hi-p.lo,2000)*T[i][1];
    p.outs[i]=evaluate(p.points[i],r);
  }
  printf("nodes %d %d\n",p.lo,p.hi);
 }
}
