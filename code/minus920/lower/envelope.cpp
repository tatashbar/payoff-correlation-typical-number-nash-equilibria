// g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math envelope.cpp -o envelope
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cassert>
#include <vector>
#include <cstdlib>
using namespace std;
double lo(double x){return x-0x1p-50*fabs(x)-1.e-292;}
double hi(double x){return x+0x1p-50*fabs(x)+1.e-292;}
struct I{
 double a,b;
 I(double a=0.):a(lo(a)),b(hi(a)){}
 I(double a,double b):a(lo(a)),b(hi(b)){}
};
I operator+(I a,I b){return I(a.a+b.a,a.b+b.b);}
I operator-(I a,I b){return I(a.a-b.b,a.b-b.a);}
I operator*(I a,I b){double p=a.a*b.a,q=a.a*b.b,r=a.b*b.a,s=a.b*b.b;
 return I(min(min(p,q),min(r,s)),max(max(p,q),max(r,s)));}
I operator/(I a,I b){assert(b.a>0);return a*I(1/b.b,1/b.a);}
I sq(I x){double z=x.a*x.a,t=x.b*x.b;return I(x.a<=0 && x.b>=0?0:min(z,t),max(z,t));}
I ri(I x){return I(sqrt(x.a),sqrt(x.b));}
I expbound(double t){assert(abs(t)<200);
 double x=t/512,y=1;
 for(int n=19;n;n--)y=1+(x*y)/n;
 for(int j=0;j<9;j++) y*=y;
 return I(y*(1-1.e-10),y*(1+1.e-10));
}
I ei(I t){return I(expbound(t.a).a,expbound(t.b).b);}
const int N=2048,G=11*N;
double raw[2*G+1][9];
struct Moments {
 int f,l;
 Moments(I t){
  f=floor(t.a*N)+G;l=ceil(t.b*N)+G;
  if(f<0||l>2*G){fprintf(stderr,"grid error %g %g\n",t.a,t.b);abort();}
 }
 I operator[](int j){return I(raw[f][j],raw[l][j]);}
};
// Integral of (m+cR)^4 against exp(A R - d R²/2) for R≥0
I quart(I m,I c,I A,I d){
 I t=ri(d);Moments M(A/t);c=c/t;
 return (sq(sq(m))*M[0]+4*sq(m)*m*c*M[1]+6*sq(m*c)*M[2]+4*m*sq(c)*c*M[3]+sq(sq(c))*M[4])/t;
}
void accum(vector<I>& r,I z,I w,I W){
 I b=I(.763047,.763049)-I(.756894,.756896)*z;
 I h=I(.020601,.020604)*z+I(.198000,.198003)*w;
 I k(.235860,.235862),l(.474777,.474780),s(.578530,.578534),a=(h-k*b)/l;
 Moments A(a),B(b);
 I H0=s/l,Z=H0*A[0]+B[0],m=H0*A[1]/(l*Z),d=B[1]/Z;
 I x2=H0*A[2]/(sq(l)*Z),v2=B[2]/Z;
 I H=x2-sq(m),C=k*H+m*d,K=sq(k)*H+2*k*m*d+v2-sq(d);
 I x3=H0*A[3]/(sq(l)*l*Z),v3=B[3]/Z;
 I M3=x3-3*m*x2+2*m*sq(m),V3=3*v2*d-v3-2*sq(d)*d;
 I M21=d*(x2-2*sq(m)),M12=m*(2*sq(d)-v2);
 I E3=M3,E2=k*M3+M21,E1=sq(k)*M3+2*k*M21+M12,E0=k*sq(k)*M3+3*sq(k)*M21+3*k*M12+V3;
 I delta=.02,y=d-k*m,g=a+2*delta*(k*y-.3*m)/l,j=b-2*delta*y;
 I f=1-2*delta*(.3+sq(k))/sq(l),u=1-2*delta;
 I R=ei(delta*(.3*sq(m)+sq(y)))/Z;
 I QX=R*(H0*quart(I(0.)-m,1/l,g,f)+quart(I(0.)-m,0,j,u));
 I QT=R*(H0*quart(y,k/l,g,f)+quart(y,-1,j,u));
 I Z8=(H0*A[8]/(sq(sq(sq(l)))*Z)+sq(sq(sq(m))));
 I h4=H0*A[4]/(sq(sq(l))*Z)-4*m*x3+6*sq(m)*x2-3*sq(sq(m));
 I v[]={H*C,K*C,H*K,sq(E0),sq(E1),sq(E2),sq(E3),sq(QX),sq(QT),QX*QT,h4,Z8};
 for(int n=0;n<12;n++)r[n]=r[n]+v[n]*W;
}
#ifndef MARG
int main(int argc,char**argv){
 FILE*f=fopen("moments.bin","rb");assert(f&&fread(raw,sizeof raw,1,f)==1);fclose(f);
 int m=atoi(argv[1]); vector<I> r(12);
 for(int i=-10*m;i<10*m;i++)for(int j=-10*m;j<10*m;j++){
  I z(double(i)/m,double(i+1)/m),w(double(j)/m,double(j+1)/m);
  I W=ei((sq(z)+sq(w))*(-.5))/(I(6.28318530717958,6.28318530717959)*sq(I(m)));
  accum(r,z,w,W);
 }
 const char*names[]={"HC","KC","HK","E0^2","E1^2","E2^2","E3^2","QX^2","QT^2","QXQT","X^4","X^8"};
 printf("mesh = 1/%d\n",m);
 for(int n=0;n<12;n++)printf("%s %.12g %.12g\n",names[n],r[n].a,r[n].b);
}
#endif
