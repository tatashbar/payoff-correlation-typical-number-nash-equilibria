#include "path.cpp"
I absI(I a){return {std::max({0.,-a.h,a.l}),mag(a)};}
I powI(I a,int exp){I b=1;for(int i=0;i<exp;++i)b=b*a;return b;}
struct D{
 I a,rad;
 D():a(0),rad(0){}
 D(int a):a(a),rad(0){}
 D(I a,I rad):a(a),rad(rad){}
 I mod()const{return absI(a)+rad;}
 I real()const{return a+pm(rad.h);}
};
D operator+(D x,D y){return {x.a+y.a,x.rad+y.rad};}
D operator-(D x,D y){return {x.a-y.a,x.rad+y.rad};}
D operator*(D x,D y){return {x.a*y.a,x.mod()*y.rad+x.rad*absI(y.a)};}
D inv(D x){return {1/x.a,x.rad/(x.a*(x.a-x.rad))};}
D operator/(D x,D y){return x*inv(y);}
D root(D x){return {rt(x.a),x.rad/(rt(x.a)+rt(x.a-x.rad))};}
using DV=std::array<D,6>;
struct Quant{D a0,a1,a2,s,v,delta,omega,L,p,mu;};
Quant pars(DV z,D r){
 auto [s,t,v,l,c,e]=z;D th=r*c,p=l*(1+s*s-t*t)-th*(c+2*e),mu=l*t*t,L=root(l+th*th),d=th/L,w=root(p)/L;
 return {d*v,(th*s-r*e/s)/L,root(mu-(r*e/s)*(r*e/s))/L,s,v,d,w,L,p,mu};
}
template<class G> I coeff(int k,G fn){
 I s=0;for(int i=0;i<N;i++)s=s+T[i][k]*fn(i);
 return Q(k==0?1:2,N)*s;
}
const int M=8;
using Poly=std::array<V,M+1>;
struct Center{Poly x;I c,h;};
Center make(const Patch& p){
 Center a;a.c=Q(p.lo+p.hi,2000);a.h=Q(p.hi-p.lo,2000);
 for(int k=0;k<=M;k++)for(int j=0;j<6;j++)a.x[k][j]=exact(mid(coeff(k,[&](int i){return p.points[i][j];})));
 return a;
}
DV box(Center a,I rho,I radius){
 DV out;
 for(int j=0;j<6;j++){
  I h=radius;
  for(int k=1;k<=M;k++)h=h+absI(a.x[k][j])*((powI(rho,k)+1/powI(rho,k))/2);
  out[j]=D(a.x[0][j],h);
 }
 return out;
}
V endpoint(Center a,int sign){
 V out{};for(int j=0;j<6;j++)for(int k=0;k<=M;k++)out[j]=out[j]+((k%2==1)?sign:1)*a.x[k][j];
 return out;
}
I analytic(Center a,I rho,I radius,bool debug=false){
 DV x=box(a,rho,radius),x0{};
 for(int k=0;k<6;k++)x0[k]=D(a.x[0][k],0);
 auto b=pars(x0,D(a.c,0));
 auto f=pars(x,D(a.c,a.h*((rho+1/rho)/2)));
 D sy=b.s/f.s, v=(b.v-f.v)/f.s;
 D tx=b.a2/f.a2, ty=(b.a1-f.a1*sy)/f.a2, tv=(b.a0-f.a0-f.a1*v)/f.a2;
 I h=sqr((tx-1).mod())+sqr(ty.mod())+sqr((sy-1).mod());
 I shift=sqr(tv.mod())+sqr(v.mod());
 I ratio=f.omega.mod()/(f.omega.a-f.omega.rad);
 if(debug)printf("ell %.3g tau %.3g T %.5g shift %.5g d %.5g ratio %.5g\n",rho.h,radius.h,sqrt(h.h),sqrt(shift.h),f.delta.mod().h,ratio.h);
 check(h.h<.25*.25&&shift.h<.25*.25&&ratio.h<1.5&&f.delta.mod().h<.86);
 check(b.s.mod().h<.95&&b.v.mod().h<1.2&&b.a0.mod().h<.55&&(sqr(b.a1.mod())+sqr(b.a2.mod() )).h<.71);
 check(f.s.mod().h<1&&f.v.mod().h<2&&f.mu.mod().h<1&&f.p.mod().h<1&&f.L.mod().h<1&&x[4].mod().h<1&&x[5].mod().h<1);
 I k=Q(9,10)-2*rt(h), a0=1+b.v.mod(), a1=b.s.mod();
 check(b.v.mod().l>.6&&sqr(a1).l>(sqr(b.a1.mod())+sqr(b.a2.mod())).h);
 I mass=sq(1+rt(h))*ex(Q(11,2)*shift)/k;
 I ub=2+sq(1+ratio)*mass*(sq(a0)+2*a0*a1*rt(pi/(2*k))+2*sq(a1)/k);
 check(ub.h<800);return ub;
}
I normBound(I rho){I a=1;for(int k=1;k<N;k++)a=a+2*powI(rho,2*k); return rt(a);}
double interpErr(I rho,I d,I bound){
 return (4*bound*powI(d/rho,N)/(1-d/rho)).h;
}
template<class G> I interpRange(I d,G fn){
 I a=coeff(0,fn);
 for(int k=1;k<N;k++)a=a+pm((absI(coeff(k,fn))*powI(d,k)).h);
 return a;
}
I imax(I a,I b){return {std::max(a.l,b.l),std::max(a.h,b.h)};}
I sumChebDerivative(Center a,int j){
 I v=a.x[1][j];
 for(int k=2;k<=M;k++)v=v+pm((k*k*absI(a.x[k][j])).h);
 return v/a.h;
}
void checkPatch(Patch& p,Center a){
 const I rho=6,d=Q(102,100),tau=Q(6,1000),eps=Q(1,100000)/1000000;
 const I bigTau=Q(1,2000);
 analytic(a,rho,bigTau);I magn=analytic(a,d,tau);
 I Hess=4*magn/sq(tau*Q(99,100));
 I diff(0);
 for(int i=0;i<N;i++)for(int j=0;j<6;j++){
  I e=-p.points[i][j];for(int k=0;k<=M;k++)e=e+T[i][k]*a.x[k][j];diff=imax(diff,absI(e));
 }
 check(diff.h<1.e-12);
 JV F=p.outs[N/2].F;
 Mat C=approximate_inverse(F);
 I normC=0;
 for(auto& row:C){I m=0;for(I el:row)m=m+absI(el);normC=imax(normC,m);}
 I corr=normC*Q(1,2)*Hess*sq(diff),nodeRes=0;
 for(int i=0;i<N;i++){
  V z{};
  for(int j=0;j<6;j++){
   I e=-p.points[i][j];for(int k=0;k<=M;k++)e=e+T[i][k]*a.x[k][j];z[j]=e;
  }
  V res{};
  for(int j=0;j<6;j++){
   auto& a=p.outs[i].F[j];
   res[j]=a.f; for(int k=0;k<6;k++)res[j]=res[j]+a.d[k]*z[k];
  }
  for(int j=0;j<6;j++){
   I v=0;for(int k=0;k<6;k++)v=v+C[j][k]*res[k];
   nodeRes=imax(nodeRes,absI(v));
  }
 }
 I residual=normBound(d)*(nodeRes+corr)+exact(interpErr(rho,d,800))*normC;
 I defect=0;
 for(int j=0;j<6;j++){
  I row=0;
  for(int k=0;k<6;k++){
   I cell=interpRange(d,[&](int i){
    I v=(j==k);
    for(int l=0;l<6;l++)v=v-C[j][l]*p.outs[i].F[l].d[k];
    return v;
   });
   row=row+absI(cell);
  }
  defect=imax(defect,row);
 }
 defect=defect+normC*(Hess*diff*normBound(d)+exact(interpErr(rho,d,800/bigTau)));
 I rad=(p.lo< -450?8:2)*eps;
 I q=defect+normC*Hess*rad;
 I outcome=residual+q*rad;
 printf("P %d C%.3g H%.3g diff=%.3g resid=%.3g defect=%.3g q=%.3g outcome=%.3g\n",p.lo,normC.h,Hess.h,diff.h,residual.h,defect.h,q.h,outcome.h);
 check(q.h<.55&&outcome.h<.98*rad.l);
 auto x=box(a,1,rad);
 D r(a.c,a.h);
 auto y=pars(x,r);I l=y.L.real();
 I d1=sumChebDerivative(a,0),d2=sumChebDerivative(a,1),d4=sumChebDerivative(a,3),d5=sumChebDerivative(a,4),d6=sumChebDerivative(a,5);
 I c=x[4].real(),e=x[5].real(),s=x[0].real(),t=x[1].real(),lam=x[3].real();
 I err=rad/(a.h*((d+1/d)/2-1));
 d1=d1+pm(err.h); d2=d2+pm(err.h); d4=d4+pm(err.h); d5=d5+pm(err.h); d6=d6+pm(err.h);
 I slope=c*(c+2*e);
 I deriv=2*(c+e)*d5+2*c*d6;
 I pd=(1+sq(s)-sq(t))*d4+2*lam*(s*d1-t*d2)-slope-r.real()*deriv;

 IT checks;
 for(int j=0;j<3;j++){
  checks[j]=interpRange(1,[&](int i){return p.outs[i].M[j];})+pm(interpErr(rho,I(1),300000));
  checks[j]=checks[j]+pm(((rad+normBound(1)*diff)*300000/(tau*Q(99,100))).h);
 }
 check(y.p.real().l>0 && y.p.real().h<.5 && lam.l>0 && t.l>0 && t.h<1 && s.l>0 && x[2].real().l>0 && (y.mu.real()-sqr(r.real()*e/s)).l>0);
 check(checks[0].l>0&&checks[1].l>0&&checks[2].l>0);
 I sigma=(rt(checks[0]*checks[1])+checks[2])/sq(l);
 I stab=sigma*(1+imax(0,r.real()));
 check(slope.l>.05&&slope.h<.31&&deriv.h<-.036&&pd.h<-.003&&stab.h<.96);
 printf("D %d Sp=%.6g:%.6g Spp=%.6g pp=%.6g err=%.3g sigma=%.6g stab=%.6g\n",p.lo,slope.l,slope.h,deriv.h,pd.h,err.h,sigma.h,stab.h);
}
// Earlier anchor centers. Endpoints use half-widths specified in the text.
const std::map<int,std::array<double,6>> anchors={
 {-450,{.7568952613739174,.483124080847884,.763047757503213,.1697838779243591,.524135788969292,-.03465272998583377}},
 {-250,{.6582296431638105,.43481174090417823,.8706667469165356,.21839869959122735,.448111284602678,-.025413110609282676}},
 {0,{.603777635988475,.4010521641293752,.9702941684202102,.25214336224089,.377540664920245,-.01836175245594}},
 {400,{.5673036953325737,.3719855203948648,1.080739186022936,.27613850727899936,.30166624178198,-.012084575685130109}}
};
int main(){
 init(); readpoints();
 doobs();
 int count=0;
 V previous{};
 for(auto& p:ps){
   Center a=make(p);checkPatch(p,a);
   V first=endpoint(a,-1);
   if(p.lo!=-600)for(int j=0;j<6;j++)check(mag(first[j]-previous[j])<1.e-13);
   for(const auto& [key,anchor]:anchors)if(p.lo<=key&&key<p.hi){
     ++count;
     I u=Q(2*key-p.lo-p.hi,p.hi-p.lo); I t[M+1]={1,u};
     for(int k=2;k<=M;k++)t[k]=2*u*t[k-1]-t[k-2];
     for(int j=0;j<6;j++){
       I err=-exact(anchor[j]);
       for(int k=0;k<=M;k++)err=err+a.x[k][j]*t[k];
       check(mag(err)<1.e-12);
     }
   }
   previous=endpoint(a,1);
 }
 check(count==4 && ps.size()==83);
 printf("PASS 83 patches, 1992 nodes, 82 joins, 4 anchors.\n");
}
