#define MARG
#include "envelope.cpp"
I logcut(I b){
 // Returns a valid UPPER bound only: the series is evaluated at the smallest value of 1-b^2.
 // The lower endpoint is not a lower bound when b is a proper interval. Callers use .b only.
 // -.5 log(1-b^2) via atanh of a ratio after dyadic scaling
 I t=1-sq(b); I d=0;
 while(t.a<.75){t=t*2; d=d+I(.3465735902799726,.3465735902799727);}
 t=I(t.a); I r=(1-t)/(1+t);assert(fabs(r.a)<.21&&fabs(r.b)<.21);
 I w=r;
 for(int j=1;j<18;j++){d=d+w/(2*j-1);w=w*sq(r);}
 return d+I(-1e-18,1e-18);
}
I ab(I b){return ri(sq(b).a>0?sq(b):I(1));} // not used
struct Side {
 I a,b,f,base,c0,c1,c2,sigma,right,left;
 Side(I a,I b):a(a),b(b){
    f=b/(1-sq(b));
    I chi(.52413,.52414),V(.830,.831);
    base=logcut(b)-sq(b)/(1-sq(b))*V;
    c0=base+.556*sq(f);c1=I(.628,.706)*f-chi*b;
    c2=logcut(b)+I(max(fabs(b.a),fabs(b.b)))/(1+I(max(fabs(b.a),fabs(b.b))))*V;
    sigma=.746*ri(1-sq(a));
    right=I(.52413,.52414)*(a-b)+sigma;
    I raw=I(.28826,.28829)+I(.235860,.235862)*a-chi*b;
    right=I(min(right.b,raw.b));
    left=chi*(a-b)-sigma;
 }
 I pivot(I v){
   if(v.a>=0)return v*right;
   if(v.b<=0)return v*left;
   return I(max((v*right).b,(v*left).b));
 }
 I gain(I g,I h){return c2+.5*(pivot(g+h)+pivot(g-h));}
};
int main(){
 const int D=10000;
 int mesh[]={-4940,-4500,-4000,-3500,-3000,-2500,-2000,-1500,-1000,-750,-500,-350,-200,200,350,500,750,1000,1250,1500,1750,2000,2250,2500,2750,3000,3250,3500,3750,4000,4250,4500,4750,5000,5250,5500,5750,6000,6250,6500,6750,7000,7250,7500,7750,8000,8250,8500,8750,9000,9200,9400,9600,9700,9800,9900,9950,9975,9990,9998};
 const int N=sizeof(mesh)/sizeof(*mesh)-1;
 FILE *fp=fopen("unresolved.csv","wb");assert(fp);
 fprintf(fp,"u1_min_1e4,u1_max_1e4,u2_min_1e4,u2_max_1e4,pplus_min_10,pplus_max_10,abs_pminus_min_10,abs_pminus_max_10\n");
 long ct=0,un=0,cn=0,cs=0,co=0;
 for(int i=0;i<N;i++)for(int j=0;j<=i;j++){
  if(mesh[i]==-200&&mesh[j]==-200)continue;
  I a=I(mesh[i],mesh[i+1])/D,b=I(mesh[j],mesh[j+1])/D;
  I ad=(1-sq(a))*(1-sq(b)),k=I(9)/29,A=k*(1+a*b)/ad,M=k*(1-a*b)/ad;
  Side X(a,b),Y(b,a);
  I P=A*(1.37*A-.5),Q=M*(1.37*M-.5);
  for(int x=-31;x<31;x++){
   I t=I(x,x+1)/10,g=A*t;
   I base=X.c0+Y.c0+(X.c1-Y.c1)*g+P*sq(t);
   int begin=-1;
   for(int y=0;y<=20;y++){
    bool pending=false;
    if(y<20){
     ct++;
     I s=I(y,y+1)/10,h=M*s;
     if((base+Q*sq(s)).b<0)cn++;
     else if((X.gain(g,h)+Y.gain(0-g,h)-.5*(A*sq(t)+M*sq(s))).b<0)cs++;
     else{pending=true;un++;}
    }
    if(pending&&begin==-1)begin=y;
    if(!pending&&begin>=0){
       fprintf(fp,"%d,%d,%d,%d,%d,%d,%d,%d\n",mesh[i],mesh[i+1],mesh[j],mesh[j+1],x,x+1,begin,y);co++;begin=-1;
    }
   }
  }
 }
 fclose(fp);printf("representative boxes %ld  tilted %ld  support %ld  unresolved %ld  merged rows %ld\n",ct,cn,cs,un,co);
}
