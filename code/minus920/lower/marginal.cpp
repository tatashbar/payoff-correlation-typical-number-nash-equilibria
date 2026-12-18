#define MARG
#include "envelope.cpp"
int main(){
 FILE*f=fopen("moments.bin","rb");assert(f&&fread(raw,sizeof raw,1,f)==1);fclose(f);
 for(int mode=0; mode<2;mode++){
 int m=mode?128:64,B=mode?8:4;
 I cost,sx,sv;
 for(int i=-B*m;i<B*m;i++)for(int j=-B*m;j<B*m;j++){
  I z(double(i)/m,double(i+1)/m),w(double(j)/m,double(j+1)/m);
  I b=I(.763047,.763049)-I(.756894,.756896)*z;
  I h=I(.020601,.020604)*z+I(.198000,.198003)*w;
  I k(.235860,.235862),l(.474777,.474780),s(.578530,.578534),a=(h-k*b)/l;
  Moments A(a),D(b);
  I H0=s/l,Z=H0*A[0]+D[0];
  I W=ei((sq(z)+sq(w))*(-.5))/(I(6.28318530717958,6.28318530717959)*sq(I(m)));
  if(mode){
    sx=sx+W*s*ei(.5*sq(I(max(0.,a.b))))/Z;
    sv=sv+W*ei(.5*sq(I(max(0.,b.b))))/Z;
  }else{
    if((H0*A[0]/Z).b<.5)continue;
    const int n=32, J=9*n;
    I p[J+1],sum[J+1],q;
    // conditional tail is increasing in A and decreasing in B
    I al(a.a),bh(b.b);I U=H0/(H0*Moments(al)[0]+Moments(bh)[0]);
    for(int t=1;t<=J;t++){
       I v=I(.474780)*t/n;
       p[t]=U*ei(al*v-.5*sq(v))*Moments(al-v)[0];sum[t]=sum[t-1]+p[t];
       if(t>1)p[t].a=min(p[t].a,p[t-1].a);
    }
    int r=J;
    for(int t=1;t<=J;t++){
       while(r>=1 && (p[t]+p[r]).a<=1)r--;
       if(r<=0)break;
       q=q+sum[r]+r*(p[t]-1);
    }
    if(q.a>0)cost=cost+W*q/sq(I(n));
  }
 }
 if(!mode)printf("Frechet product lower %.12g\n",cost.a);
 else printf("uniform density upper on square %.12g %.12g\n",sx.b,sv.b);
 }
}
