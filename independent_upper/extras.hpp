// Frozen Poisson kernels. All floating-point quantities select actions only.
namespace kernel{
struct Source {double a,b,h,x,y,z;};
vector<Source> src;
void load(const char* path,double amplitude){
 ifstream in(path);assert(in);
 int m,d,s;d=fit::fit.size()/128;s=128;assert(d*128==fit::fit.size()&&d>=1);
 for(int k=d-1;k>=0;--k){
   double base=ldexp(1.,-k-1);
   for(int n=0;n<s;n++){
     double a=base*(1+n/double(s)),b=a+base/s;
     Source e{a,b,(a+b)/2};
     in>>e.x>>e.y>>e.z;assert(in);
     if(amplitude){e.x*=amplitude;e.y*=amplitude;e.z*=amplitude;src.push_back(e);}
   }
 }
 double rem;assert(!(in>>rem));
}
struct Pair{
 double w=0,z=0;
 Pair operator*(double d)const{return{w*d,z*d};}
 Pair operator-(Pair x)const{return{w-x.w,z-x.z};}
};
// Integrals of g,g^2 and log-weighted versions up to x.
Pair prim(double x){return x<=2?Pair{-x*x/6,x*x*x/27}:Pair{-4/(3*x),10./27-16/(27*x*x*x)};}
Pair lprim(double x){return x<=2?Pair{-x/3,x*x/18}:Pair{-.5-2/(3*x*x),.25-4/(9*x*x*x*x)};}
// Integral of prim(2/s) from 0 to s
Pair tr(double s){return s<=1?Pair{-s*s/3,(10*s-s*s*s*s/2)/27}:Pair{2/(3*s)-1,.5-4/(27*s*s)};}
Pair at(double x){double g=x<2?-x/3:4/(3*x*x);return{g,g*g};}
}
