#include "kernel.hpp"
#include "fast.hpp"
using VD=vector<D>;
constexpr int maxbits=3;
struct PairB{I lo,hi;};
PairB diff(PairB a,PairB b){
 assert(a.hi>=b.lo);
 return {pos(a.lo-b.hi),a.hi-b.lo};
}
PairB prod(PairB a,PairB b){return {dn(a.lo,b.lo),up(a.hi,b.hi)};}
PairB prob0(I lo,I hi){
 assert(hi>=lo);
 auto calc=[](I x){
   D p=convert(x);
   int k=0;while(p.h>4*Q){p=p/D(2*Q);++k;}
   D f=expneg(p);
   for(int j=0;j<k;j++)f=f*f;
   return f;
 };
 return {calc(hi).low(),calc(lo).high()};
}
struct Law{
 V pr; PairB ex;
 Law(){}
 Law(Rate &a,int n){
   pr=fast_dist(a.v,a.mass,n);
   while(pr.size()>1&&!pr.back())pr.pop_back();
   ex=prob0(accumulate(a.v.begin(),a.v.end(),0LL),a.mass);
 }
};
Rate below(I v,I B,I x,int M,bool ref){
  if(ref){
    Rate n=low(v,B,M*3,3),p(M*3);
    highpair(n,p,x,B,v,3*M);
    return n;
  }
  auto n=low(v,B,M*2,2); n.v.resize(4*M+1);
  assert(x<=4*U&&x>=B);
  for(int j=B*M/U;j<4*M;j++){
    I p=max(B,j*U/M),q=min(x,(j+1)*U/M);
    if(q<=p)continue;
    I mass=dn(v-U,q-p),hi=up(v-U,q-p);
    I mean=dn(mass,(p+q)/2),top=up(hi,(p+q+1)/2);
    n.v[j]+=pos((j+1)*mass-M*top);n.v[j+1]+=pos(M*mean-j*hi);n.mass+=hi;
  }
  return n;
}
struct LowData{
 Law total,rest;PairB empty;int M;
 LowData(I l,I v,I B,I y,I x,int m,int N,bool ref):M(m/3){
   auto a=below(v,B,x,M,ref),b=below(l,B,y,M,ref);
   auto k=accumulate(b.v.begin(),b.v.end(),0LL);
   assert(k<=b.mass&&U/M<=divd(174*U/100,v));
   empty=prob0(k,b.mass);total=Law(a,N*M);
   for(int j=1;j<=3*M;j++)a.v[j]=pos(a.v[j]-b.v[j]-(b.mass-k));
   a.mass-=k;rest=Law(a,N*M);
 }
};
// Positive-part expectation between lower and upper bounds for the
// SAME rounded law. Heights and probabilities use units 10^-12.
PairB price(I a,I c,int m,const V &p,I mean,const V &n){
 int M=m/3; I A=pos(a),B=pos(-a),mass=accumulate(n.begin(),n.end(),0LL),all=mass;
 I val=0,bot=0;J moment=0;int j=0;
 for(int i=0;i<(int)p.size();++i)if(p[i]){
   I t=A+i*U/m;
   while(j<(int)n.size()&&B*M+j*c<=t*M){
     mass-=n[j];moment+=J(n[j])*(B*M+j*c);++j;
   }
   I low=I(moment/(M*U));
   val+=dn(p[i],low+dn(mass,t));
   bot+=dn(p[i],pos(dn(all-mass,t)-low-1));
 }
 assert(A+mean-val>=bot);
 return {bot,A+mean-val};
}

constexpr int fine=8;
D rat(int j,int m){return {I(J(j)*Q/m),I((J(j)*Q+m-1)/m)};}
struct Split{
    int m;
    D r,t,p0,g0;
    VD ag;
    VD middle[2];
    I lag[2],a[2],slope;
    Split(int scale,I y,I z,const Records *g):m(scale),r(g?g->r:D(Q)),t(g?g->tail:D(Q)){
        D one=Q,two=2*Q;
        D k=t*D(4*Q)/D(3*Q)/r/r;
        p0=D(max({(two/r).h,sqrtq(k*D(m*Q)).h,convert(z).h}));
        g0=k/p0/p0;
        assert(g0.l>0 && (g0*D(m*Q)).h<=Q+5000);
        for(int j=0;j<=fine+1;j++){
            D q=rat(j,fine*m);
            D d=one-sqrtq(q/g0);
            ag.push_back(p0*g0*d*d);
        }
        assert(ag.back().h==0);
        for(int d=0;d<2;d++){
            I x=d?z:y;
            auto ps=[&](int j){
                if(g)return const_cast<Records*>(g)->Psi(x,j,m);
                D p=convert(x),c=k/p/p,q=rat(j,m);
                if(q.l>=c.h)return D(0);
                D f=one-sqrtq(q/c);
                return p*c*f*f;
            };
            lag[d]=ps(0).high();
            a[d]=g?g->costU-dn(g->cL,x)-x:(4*U+2)/3+Ku(x)-x;
            slope=g?g->cL:U/3;
            for(int j=0;j<=m;j++){
                D v=ps(j);
                if(j<=1)v=v-ag[j*fine];
                middle[d].push_back(v);
                if(!v.h&&j>1)break;
            }
            middle[d].push_back(0);
        }
    }
    V law(const VD& h,I lam,int scale,int n){
       V rates(h.size()-1);
       auto eval=[&](int i){return convert(lam)*h[i];};
       D u=eval(0),v=eval(1);
       I mass=scale*(u.high()-v.low());
       for(int j=1;j+1<(int)h.size();j++){
          D w=eval(j+1);
          rates[j]=scale*pos(u.low()+w.low()-2*v.high());
          u=v;v=w;
       }
       auto p=fast_dist(rates,mass,n);
       while(p.size()>1&&!p.back())p.pop_back();
       return p;
    }
    V small(I lam){
        // Coarsen only after accumulating the independent tail.
        int n=(int(up(lam,ag[0].high())/U)+5)*m*fine;
        V p=law(ag,lam,m*fine,n);
        V a(p.size()/fine+2);
        for(int j=0;j<(int)p.size();j++){
            a[j/fine]+=p[j]*(fine-j%fine);
            a[j/fine+1]+=p[j]*(j%fine);
        }
        for(auto&z:a)z/=fine;
        assert(accumulate(a.begin(),a.end(),0LL)<=U);
        while(a.size()>1&&!a.back())a.pop_back();
        return a;
    }
    I cost(I v,int d,const V&s,const V&nn){
        V p=law(middle[d],v-U,m,(7+2*int(v/U))*m);
        int n=p.size()+s.size()-1;
        vector<DB> q(n);
        for(int i=0;i<(int)s.size();i++)if(s[i])for(int j=0;j<(int)p.size();j++)q[i+j]+=DB(p[j])*s[i];
        V t(n);
        for(int i=0;i<n;i++)t[i]=q[i]/U;
        return price(a[d],slope,m,t,up(v-U,lag[d]),nn).hi;
    }
};
map<pair<I,int>,Records> lib;
void load(){
 ifstream f("highplans.txt");I z,c;int k;
 while(f>>z>>k>>c){
    Kernel g;g.cost=c;g.r=convert(28*U/100);I rem=Q;
    for(int i=0;i<=12;i++){
        I w,p;f>>w>>p;
        assert(f&&p>=0&&p<=rem);rem-=p;
        g.tent.emplace_back(D(w),D(p));
    }
    I t,T;f>>t>>T;assert(f&&rem>=t);
    g.tail=rem;
    auto p=lib.emplace(make_pair(z,k),Records(z,g));assert(p.second);
 }
 assert(f.eof()&&lib.size()==1680);
}
Records fixedwidth(I z,int level){
  Kernel g;
  I r=divd(level*U/100,z);
  D w=convert(z),s=convert(U-r),t=convert(r),a=expneg(s*w),one=Q;
  g.r=t;g.tail=a;
  g.cost=(one+w-a*(one+t*w))/D(2*Q)+a*(D(7*Q)/D(3*Q)+s*(D(2*Q)/t-w+t*w*w/D(6*Q)));
  g.tent.push_back({w,one-a});
  return Records(z,g);
}

map<tuple<I,int,int,int>,Split> pools;
map<tuple<I,int,int,int>,array<I,4>> cache;
I exponential(I y,I l,I h,I B,I mean){
 // Markov upper comparison for the whole cell under the reference.
 I best=100*U;
 for(I t:{1,2,3,4,6,8,10,13,17,21,28,36,43}){
     I a=t*Ku(y);assert(a<=10*U);
     I s=0,w=U;
     for(I j=1;j<=38;j++){w=(up(w,a)+j-1)/j;s+=(w+2*j-2)/(2*j-1);}
     s+=w; // geometric bound
     I neg=dn(U-expu(t*B/3),divd(mean,B)+dn(l-U,y-B));
     I log=t*(y-(4*U+2)/3-Ku(y))+U+neg-up(h-U,up(y,s));
     if(log>0)best=min(best,(expu(log)+t-1)/t);
 }
 return best;
}
#include "sharpen.inc"
void run(I l,I h,I B,int m,int F,I prev){
 assert(U%(m/3)==0&&l>=U&&h<=16*U);
 I dt=h-l;
 I u=divu(up(dt,B+U),12*l),d=divd(dn(dt,B+U),12*h);
 for(int i=0;i<3;i++)d=dn(d,divd(l,h));
 auto chord=[&](I a,I b,I w){
   return (a+b+1)/2 + up(u,pos(a-b))-dn(d,pos(b-a))+(up(up(dt,dt),w)+5)/6;
 };
 I mean=lowint(l,0,B).p1;
 I total=0,after=0;
 int ctr=0;
 for(I y=5*U/2;y<4*U;){
    I z=min(4*U,y+U/F);
    auto add=[&](I a){return (up(z-y,a)+1)/2;};
    I best=2*exponential(y,l,h,B,mean);
    if(best>500){
        vector<V> ref,plans;
        for(I v:{l,h})for(I x:{y,z}){
          for(bool r:{true,false}){
            auto b=below(v,B,x,m/3,r);
            (r?ref:plans).push_back(fast_dist(b.v,b.mass,(14+int(11*v/U))*(m/3)));
          }
        }
        auto test=[&](int id){
            bool r=(id<0);
            if(id>6 && !lib.count({z,id}))lib.emplace(make_pair(z,id),fixedwidth(z,id));
            Records *g=r?nullptr:&lib.at({z,id});
            auto &a=pools.try_emplace(make_tuple(z,F,m,id),m,y,z,g).first->second;
            I val[4],j=0;auto&laws=r?ref:plans;
            auto &old=cache[make_tuple(z,F,m,id)];
            for(I v:{l,h}){
                if(v==old[0]&&B==old[1]){val[j++]=old[2];val[j++]=old[3];continue;}
                auto s=a.small(v-U);
                for(int i=0;i<2;i++){val[j]=a.cost(v,i,s,laws[j]);j++;}
            }
            old={h,B,val[2],val[3]};
            I slope=r?(U+2)/3:g->c.high();
            I cr=divu(up(up(B,B),slope),2*dn(l,l));
            I w=cr+max(up(y-divd(B,h),a.lag[0]),up(z-divd(B,h),a.lag[1]));
            I cap=r?Ku(y):U-dn(g->cL,y);
            w=up(w,chance(l,h,B,y,a.a[0],a.slope,cap,a.lag[0],mean));
            return chord(val[0],val[2],w)+chord(val[1],val[3],w);
        };
        best=min(best,test(-1));
        total+=add(best);
        int j=(l<175*U/100?0:l<24*U/10?1:l<33*U/10?2:l<5*U?3:l<8*U?4:5);
        for(int i=max(0,j-1);i<=min(6,j+1);i++)best=min(best,test(i));
        for(int f:{145,120,170})best=min(best,test(f));
        ctr++;
    }else total+=add(best);
    after+=add(best);
    y=z;
 }
 cout<<l<<" "<<h<<" "<<B<<" "<<prev<<" "<<min(prev,total)<<" "<<min(prev,after)<<endl;
}
int main(){
 load();
 int k;cin>>k;while(k--){Band p;cin>>p.l>>p.h>>p.B;bands.push_back(p);}
 I l,h,B,prev;int m,F;
 while(cin>>l>>h>>B>>m>>F>>prev)run(l,h,B,m,F,prev);
}
