#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
thread_local mt19937_64 eng;
double U(){return (eng()>>11)*0x1p-53;}
int poi(double x){return poisson_distribution<int>(x)(eng);}
double K(double x){return x<2?1-x/3:4/(3*x*x);}
constexpr int F=20;
struct Entry{float f[F];};
Entry sample(){
  double v=exp(U()*2.1),W=10;
  thread_local vector<double> H;
  double x=0,z,Hid=(v-1)*4/(3*W),price,below,above,p2,lo,hi,amo;
  for(;;){
    H.clear();
    double t=1.0-1/v;
    int n=poi(t*v*W);
    for(int j=0;j<n;j++){
      double u=U()*t, y=U()*W;
      if(y*v*(1-u)>1.68+0.35*u)H.push_back(y);
    }
    price=7./3+Hid;
    for(double y:H)price+=K(y);
    x=1.46+U()*1.45;
    int m=0;lo=0;hi=10;below=above=p2=amo=0;
    for(double y:H){
      if(y<x)m++,below+=y,lo=max(y,lo);else hi=min(hi,y),above+=K(y);
      p2+=K(y)*K(y);
      amo+=max(0.,1.-y/2.);
    }
    z=price+K(x)-1-m-x;
    if(z>-.14 && z<.27)break;
  }
  double d=0,ev=0;
  int m=0; for(double y:H)m+=y<x;
  Entry out={float(v),float(x),float(z),float(m),float(lo),float(hi),float(below),float(above+Hid),float(p2+Hid*4/(9*W*W)),float(amo)};
  H.push_back(x);
  // Past in physical units where time left is one.
  double r=1,wall=W;
  bool done=false;
  int it=0;
  for(;it<11 && !done;it++){
    double b=.75*r,newwall=W/b;
    int count=poi((newwall-wall)*(v-r));
    for(int j=0;j<count;j++)H.push_back(wall+U()*(newwall-wall));
    wall=newwall;
    double ytime=r;
    for(;;){
      ytime+=log(U())/wall;
      if(ytime<=b)break;
      double y=U()*wall,X=y*ytime;
      if(X<=3.65){
        int num=0;
        double s=4*(v-ytime)/(3*wall*ytime*ytime);
        for(double h:H){s+=K(ytime*h);num+=h<y;}
        double gain=4./3+s+K(X)-X-num;
        bool take=gain>.07;
        if(take!=(X<2))d+=take?gain:-gain;
        if(take){done=true;break;}
      }
      H.push_back(y);
    }
    r=b;
  }
  out.f[10]=d;out.f[11]=!done;out.f[12]=it;
  return out;
}
int main(int argc,char**argv){
  int n=atoi(argv[1]);
  vector<Entry> e(n);
#pragma omp parallel
  {eng.seed(284909+omp_get_thread_num());
#pragma omp for schedule(static)
    for(int i=0;i<n;i++)e[i]=sample();
  }
  fwrite(e.data(),sizeof(Entry),n,stdout);
}
