// Numerical enclosure for the local quadratic form after optimizing all tilts.
// Uses the independent-root/obstruction interval engine of code/foundation (MIT).
#include "dual_base.hpp"
constexpr int dmat=12, ntri=dmat*(dmat+1)/2;
using MatrixCov=std::array<I,ntri>;
struct TreeCov{
 MatrixCov sums[13]{};
 void include(int j,MatrixCov a){
   int k=0;
   while(j&1){for(int h=0;h<ntri;h++) a[h]=a[h]+sums[k][h];j>>=1;++k;}
   sums[k]=a;
 }
};
// Coordinates are cd, hd, md, psi*d, ca, ha, ma, psi*a, d^2, da, a^2, J.
MatrixCov contribute(I c,I h,I m,I psi,I slack,I theta,I p,I M2,I M3,I M4,I Z2,I Z3,I Z4,I wt) {
 // Triangular x,z moments are separated, xz=0 on both rays.
 I d[5][5]={};
 I means[5]={m,slack,M2,Z2,p};
 d[0][0]=M2;d[0][2]=M3;d[0][4]=m;
 d[1][1]=Z2;d[1][3]=Z3;
 d[2][2]=M4;d[2][4]=M2;d[3][3]=Z4;d[4][4]=p;
 for(int i=0;i<5;i++)for(int j=i;j<5;j++)d[i][j]=d[j][i]=d[i][j]-means[i]*means[j];
 I T[6][5]={{1},{-theta,-1},{-2*m,0,1},{slack+2*theta*m,m,-theta},
            {-2*theta*(slack+theta*m),-2*(slack+theta*m),sq(theta),1},{0,0,0,0,1}};
 I rows[6][5]={},cov[6][6]={};
 for(int i=0;i<6;i++)for(int k=0;k<5;k++)if(T[i][k].l!=0||T[i][k].h!=0)
    for(int j=0;j<5;j++) rows[i][j]=rows[i][j]+T[i][k]*d[k][j];
 for(int i=0;i<6;i++)for(int j=i;j<6;j++){
    I s=0;for(int k=0;k<5;k++)if(T[j][k].l!=0||T[j][k].h!=0)s=s+rows[i][k]*T[j][k];
    cov[i][j]=wt*s;
 }
 I ff[4]={c,h,m,psi}; MatrixCov out; int pos=0;
 int cls[12]={0,0,0,0,1,1,1,1,2,3,4,5};
 for(int i=0;i<12;i++) for(int j=i;j<12;j++){
     I term=cov[cls[i]][cls[j]];
     if(i<8)term=term*ff[i%4];
     if(j<8)term=term*ff[j%4];
     out[pos++]=term;
 }
 return out;
}
MatrixCov dual_integrate(V x,I r) {
 auto [s,t,v,lam,chi,eta]=x;
 I th=r*chi,p=lam*(1+s*s-t*t)-th*(chi+2*eta),mu=lam*t*t;
 I L=rt(lam+th*th),delta=th/L,w=rt(p)/L;
 I a0=delta*v,a1=(th*s-r*eta/s)/L,a2=rt(mu-(r*eta/s)*(r*eta/s))/L;
 I alpha=a1/a2,beta=rt(1+sq(alpha));
 check(mag(a0)<.4&&a2.l>.35&&a2.h<.425&&mag(alpha)<1.01);
 check(s.l>.56&&s.h<.76&&v.l>.76&&v.h<1.1);
 check(mag(delta)<.5&&L.l>.47&&L.h<.55&&p.l>.28&&p.h<.35);
 check(mag(th)<.26);
 check(t.l>0&&t.h<.5&&mu.l>.03&&lam.l>.16);
 check((a2*beta).h<.6);
 auto us=grid(32,a2*beta,a0);
 auto ys=grid(32,s,v);
 check(us.size()==2048&&ys.size()==2048);
 for(auto& z:us)z.w=z.w*beta*ex(-sq(alpha*z.x)/2);
 for(auto& z:ys)z.w=z.w*ex(-sq(alpha*z.x)/2);
 std::vector<MatrixCov> tab(2048);
 #pragma omp parallel for
 for(int i=0;i<2048;i++){
   Node node=us[i];
   I A=node.u,fa=w*node.f,ga=w+A*fa;
   TreeCov inner;
   for(int j=0;j<2048;j++){
    Node yy=ys[j];
    I B=yy.u,y=yy.x,fb=yy.f,gb=1+B*fb;
    I den=1/(fa+fb),P=fa*den,m=ga*den/L,z=gb*den;
    I c=-s*y,h=L*A-th*B,psi=B-z-th*m;
    I m2=(P+A*L*m)/sq(L),m3=(2*m+A*L*m2)/sq(L),m4=(3*m2+A*L*m3)/sq(L);
    I z2=1-P+B*z,z3=2*z+B*z2,z4=3*z2+B*z3;
    I wt=node.w*yy.w*quickexp(beta*alpha*node.x*y);
    inner.include(j,contribute(c,h,m,psi,z,th,P,m2,m3,m4,z2,z3,z4,wt));
   }
   tab[i]=inner.sums[11];
 }
 TreeCov outer;
 for(int i=0;i<2048;i++)outer.include(i,tab[i]);
 auto M=outer.sums[11];
 for(auto& z:M)z=z+pm(1.e-8);
 return M;
}
void anchor(I r,V x,int a,int b){
 printf("anchor %d %d\n",a,b);
 for(auto& z:x){z=z+pm(Q(2,100000000).h);printf("bbox %a %a\n",z.l,z.h);}
 auto R=dual_integrate(x,r);
 for(auto z:R)printf("cov %a %a\n",z.l,z.h);
}
int main(int argc,char** argv) {
 std::setbuf(stdout,nullptr);
 check(std::fegetround()==FE_TONEAREST);
 if(argc==1 || std::atoi(argv[1])==1)anchor(Q(-9,20),V{exact(.7568952613739174),exact(.483124080847884),exact(.763047757503213),exact(.1697838779243591),exact(.524135788969292),exact(-.03465272998583377)},-9,20);
 if(argc==1 || std::atoi(argv[1])==2)anchor(Q(-1,4),V{exact(.6582296431638105),exact(.43481174090417823),exact(.8706667469165356),exact(.21839869959122735),exact(.448111284602678),exact(-.025413110609282676)},-1,4);
 if(argc==1 || std::atoi(argv[1])==3)anchor(Q(2,5),V{exact(.5673036953325737),exact(.3719855203948648),exact(1.080739186022936),exact(.27613850727899936),exact(.30166624178198),exact(-.012084575685130109)},2,5);
}
