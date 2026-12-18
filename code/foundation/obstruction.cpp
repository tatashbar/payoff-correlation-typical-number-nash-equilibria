// Off-center scalar roots, obstruction to the particular determinant test.
// Interval operators and GL64 grid adapted from rs_root.cpp of the Gaussian
// paper's repository (version 1.0). See LICENSE for the MIT terms.
#include <algorithm>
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
double down(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x,INFINITY);}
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
} mp;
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
struct Node {I f,u,x,w;};
std::vector<Node> grid(int nPanels,I alpha,I shift){
 std::vector<Node> nodes;
 I r=Q(12,nPanels);
 for(int j=0;j<nPanels;j++){
  I mid=-12+(2*j+1)*r;
  for(auto g: glrule(64)){
    I x=mid+r*g.x;
    I u=alpha*x+shift;
    I f=norm*ex(sq(u)/2)*Phi(u);
    nodes.push_back({f,u,x,r*g.w*phi(x)});
  }
 }
 return nodes;
}
// Directed enclosure for exp(x) on [-256,256]. Degree ten after reduction.
I quickexp(I x){
 static const I c[11]={1,1,Q(1,2),Q(1,6),Q(1,24),Q(1,120),Q(1,720),
                       Q(1,5040),Q(1,40320),Q(1,362880),Q(1,3628800)};
 check(mag(x)<=256);
 x=x/2048;
 I y=c[10];
 for(int i=9;i>=0;--i)y=y*x+c[i];
 y=y+pm(1.e-17);
 for(int i=0;i<11;++i)y=sq(y);
 return y;
}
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
struct Sums{
 Pack sums[13]{};
 void include(int j,Pack a,int count){
   int k=0;
   while(j&1){for(int h=0;h<count;h++) a[h]=a[h]+sums[k][h];j>>=1;++k;}
   sums[k]=a;
 }
};
using JV=std::array<Jet,6>;
JV evaluate(V point,I correlation,bool jac){
 JV x;
 for(int i=0;i<6;i++){x[i].f=point[i];x[i].d[i]=1;}
 auto [s,t,v,lam,chi,eta]=x;
 Jet r(correlation), th=r*chi, p=lam*(1+s*s-t*t)-th*(chi+2*eta), mu=lam*t*t;
 Jet L=root(lam+th*th), delta=th/L, w=root(p)/L;
 Jet a0=delta*v,a1=(th*s-r*eta/s)/L,a2=root(mu-(r*eta/s)*(r*eta/s))/L;
 Jet alpha=a1/a2;
 check(mag(a0.f)<.4&&a2.f.l>.35&&a2.f.h<.425&&mag(alpha.f)<1.01);
 check(s.f.l>.56&&s.f.h<.76&&v.f.l>.76&&v.f.h<1.1);
 check(mag(delta.f)<.5&&L.f.l>.47&&L.f.h<.55&&p.f.l>.28&&p.f.h<.35);
 check(t.f.l>0&&t.f.h<.5&&mu.f.l>.03&&lam.f.l>.16);
 I beta=rt(1+sq(alpha.f));check((a2.f*beta).h<.6);
 auto us=grid(32,a2.f*beta,a0.f);
 auto ys=grid(32,s.f,v.f);
 check(us.size()==2048&&ys.size()==2048);
 for(auto& z:us)z.w=z.w*beta*ex(-sq(alpha.f*z.x)/2);
 for(auto& z:ys)z.w=z.w*ex(-sq(alpha.f*z.x)/2);
 Sums outer;
 int count=jac?51:6;
 for(int i=0;i<2048;i++){
   Node node=us[i];
   I A=node.u,fa=w.f*node.f,ga=w.f+A*fa, d=delta.f;
   Sums inner;
   for(int j=0;j<2048;j++){
    Node yy=ys[j];
    I B=yy.u,y=yy.x,xx=beta*node.x-alpha.f*y,fb=yy.f,gb=1+B*fb;
    I den=1/(fa+fb),P=fa*den,a=ga*den,b=gb*den;
    I E=B-b-d*a,Va=P+A*a-a*a,R=a*b-d*Va;
    Pack values={a*a,E*E,b+d*a,P,R,a*E};
    I wt=node.w*yy.w*quickexp(beta*alpha.f*node.x*y);
    if(jac){
      I dp=P*(1-P),da=a*(1-P),db=-b*P,de=-db-d*da,dva=dp+(A-2*a)*da;
      V dw={2*a*da,2*E*de,-de,dp,da*b+a*db-d*dva,da*E+a*de};
      V dd={0,-2*E*a,a,0,-Va,-a*a};
      I ux=xx/a2.f,uy=(y-alpha.f*xx)/s.f;
      // Gaussian score at fixed A,B for (a0,a1,a2,v,s).
      I scores[5]={ux,ux*y,(xx*xx-1)/a2.f,uy,uy*y-1/s.f};
      for(int k=0;k<6;k++){
       for(int m=0;m<5;++m)values[6+6*m+k]=scores[m]*values[k];
       values[36+k]=dw[k];values[42+k]=dd[k];
      }
      I Vb=1-P+B*b-b*b;
      I py=Vb-2*d*a*b+d*d*Va-1;
      values[48]=py*py; values[49]=Va*Va; values[50]=R*R;
    }
    for(int k=0;k<count;k++)values[k]=values[k]*wt;
    inner.include(j,values,count);
   }
   outer.include(i,inner.sums[11],count);
 }
 Pack M=outer.sums[11];
 for(int k=0;k<count;k++)M[k]=M[k]+pm(1e-11);
 JV obs;
 std::array<Jet,7> args={a0,a1,a2,v,s,logj(w),delta};
 for(int i=0;i<6;i++){
  obs[i].f=M[i];
  if(jac)for(int j=0;j<6;j++) for(int k=0;k<7;k++)obs[i].d[j]=obs[i].d[j]+M[6+6*k+i]*args[k].d[j];
 }
 if(jac){
  I A=sq(s.f)*M[48]/mu.f,D=mu.f*M[49]/(sq(s.f)*sq(sq(L.f))),B=M[50]/sq(L.f);
  print("A0",A); print("D0",D); print("B0",B);
  
  I absr=correlation.l>0?correlation:-correlation;
  I U=rt(A*D)+B,V0=absr*(A+D+2*B),C2=2*absr*(A+B)*(D+B);
  I lower=(U+V0+rt(sq(U-V0)+4*C2))/2;
  print("lower majorant",lower);
  I refined=(1+absr)*U;
  print("rescaled test",refined);
  if(correlation.h<-.4) check(refined.l>up(1.0328));

  else {
    check(lower.l>up(correlation.h<0 ? 1.05975 : 1.05865));
    check(refined.h<down(.80));
  }
 }
 return {obs[0]-L*L*s*s,obs[1]-mu,obs[2]-v,p-obs[3],chi-obs[4]/L,eta-obs[5]/L};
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
void run(I r,V center){
 print("r",r); V box=center;
 I radius=Q(1,10000000);
 for(I& q:box)q=q+pm(radius.h);
 auto at=evaluate(center,r,false);
 auto F=evaluate(box,r,true);
 Mat C=approximate_inverse(F);
 for(int i=0;i<6;i++){
  I res=0,row=0;
  for(int j=0;j<6;j++){
   res=res+C[i][j]*at[j].f;
   I g=(i==j);
   for(int k=0;k<6;k++)g=g-C[i][k]*F[k].d[j];
   row=row+exact(mag(g));
  }
  print("center",center[i]);print("preconditioned residual",res);print("row bound",row);
  check(row.h<down(.05) && mag(res)<down(1.e-8) && (exact(mag(res))+row*radius).h<radius.l);
 }
 std::puts("PASS: isolated root and failure for every b");
}
int main(int argc,char** argv){
 std::setbuf(stdout,nullptr);
 check(std::fegetround()==FE_TONEAREST);
 std::printf("MPFR %s / GL64 x GL64, 32 x 32 panels\n",mpfr_get_version());
 if(argc==1 || std::atoi(argv[1])==1)run(Q(-9,20),V{exact(.7568952613739174),exact(.483124080847884),exact(.763047757503213),exact(.1697838779243591),exact(.524135788969292),exact(-.03465272998583377)});
 if(argc==1 || std::atoi(argv[1])==2)run(Q(-1,4),V{exact(.6582296431638105),exact(.43481174090417823),exact(.8706667469165356),exact(.21839869959122735),exact(.448111284602678),exact(-.025413110609282676)});
 if(argc==1 || std::atoi(argv[1])==3)run(Q(2,5),V{exact(.5673036953325737),exact(.3719855203948648),exact(1.080739186022936),exact(.27613850727899936),exact(.30166624178198),exact(-.012084575685130109)});
}
