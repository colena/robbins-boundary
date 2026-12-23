// Positive interval arithmetic at an internal scale 10^16.
// Subtraction is the positive part of the difference. Ordinary differences
// use this operator only when the exact result is nonnegative.
constexpr I Q=10000*U;
struct D {
 I l,h;
 D(I a=0):l(a),h(a){}
 D(I a,I b):l(a),h(b){assert(a>=0&&a<=b);}
 I low()const{return l/(Q/U);}
 I high()const{return (h+Q/U-1)/(Q/U);}
};
D convert(I u){return D(u*(Q/U));}
D operator+(D a,D b){return {a.l+b.l,a.h+b.h};}
D operator-(D a,D b){return {pos(a.l-b.h),pos(a.h-b.l)};}
D operator*(D a,D b){return {I(J(a.l)*b.l/Q),I((J(a.h)*b.h+Q-1)/Q)};}
D operator/(D a,D b){assert(b.l>0);return {I(J(a.l)*Q/b.h),I((J(a.h)*Q+b.l-1)/b.l)};}
I rootq(I x){assert(x>=0);I y=Q*sqrtl(R(x)/Q);while(J(y)*y>J(x)*Q)--y;while(J(y+1)*(y+1)<=J(x)*Q)++y;return y;}
D sqrtq(D x){return {rootq(x.l),rootq(x.h)+1};}
D expneg(D x){
 // exp(-x) from Taylor polynomial for exp(x). For x <= 4 the
 // omitted series is bounded by 4^33/33! * 34/30 < 10^-16.
 assert(x.h<=4*Q);
 D b=Q,s=Q;
 for(I i=1;i<=32;++i){b=b*(x/D(i*Q));s=s+b;}
 return D(Q)/D(s.l,s.h+1);
}
// integral of positive part of a decreasing affine function minus q on [0,1].
D ramp(I a,I b,I q){
 assert(a>=b);
 if(q>=a)return 0;
 if(q<=b)return D(a+b-2*q)/D(2*Q);
 return D(a-q)*D(a-q)/D(2*(a-b));
}
D ramp(D a,D b,D q){
 return {ramp(a.l,min(a.l,b.l),q.h).l,ramp(max(a.h,b.h),b.h,q.l).h};
}
struct Kernel{
 D r=Q,tail=Q,cost=D(7*Q)/D(3*Q);
 vector<pair<D,D>> tent;
 // G(p) = tail * K(r*p) + sum_w prob(w)*(1-p/w)_+.
 D integral(D p)const{
   assert((p*r).h<=2*Q);
   D res=tail*(D(2*Q)/r-p+r*p*p/D(6*Q));
   for(auto [w,A]:tent)res=res+A*(w-p)*(w-p)/(D(2*Q)*w);
   return res;
 }
 void lift(D rem){
   r=r*rem;
   for(auto& [w,A]:tent)w=w/rem;
 }
 void add(const Kernel& other,D factor){
   tail=tail+other.tail*factor;
   cost=cost+other.cost*factor;
   for(auto [w,A]:other.tent)tent.push_back({w,A*factor});
 }
};
Kernel compose(I z,I T,I W,I a,Kernel frozen={},Kernel active={}){
   constexpr int N=8;
   assert(0<T&&T<W&&W<=3*U/5&&a<=2*U);
   I t[N+2]={},p[N+1]={z};
   I h=divd(a,U-W);assert(h>z);
   for(int i=1;i<=N+1;++i)t[i]=T+((W-T)*(i-1))/N;
   for(int i=1;i<=N;++i){
     I u=(t[i]+t[i+1])/2;
     I frac=divd(dn(u-T,U-W),up(W-T,U-u));
     p[i]=z+dn(h-z,frac);assert(p[i]>p[i-1]);
   }
   D rem=convert(U-W);
   frozen.lift(rem);active.lift(rem);
   Kernel out;
   out.r=frozen.r;out.cost=out.tail=D(0);
   assert(frozen.r.l==active.r.l&&frozen.r.h==active.r.h);
   D L[N+1],s[N+2],w[N+1],frozenmass,activemass;
   for(int i=0;i<=N;++i){
     w[i]=convert(p[i]);
     L[i]=frozen.integral(w[i]);
     s[i]=expneg(w[i]*convert(t[i]));
   }
   for(int i=0;i<=N;++i){
     D d=convert(t[i+1]),b=expneg(w[i]*convert(W));
     D prob=i<N?expneg(d*(w[i+1]-w[i])):D(0);
     D e=b*(D(Q)-prob);
     out.tent.push_back({w[i],s[i]-s[i+1]-e});
     out.cost=out.cost+(s[i]*(D(Q)+convert(U-t[i])*w[i])-s[i+1]*(D(Q)+convert(U-t[i+1])*w[i])-e*(D(Q)+rem*w[i]))/D(2*Q);
     if(i<N){
       frozenmass=frozenmass+e;
       out.cost=out.cost+e*convert(W)*L[i]+b*prob*d*(L[i]-L[i+1]);
     }else{
       activemass=e;
       out.cost=out.cost+e*convert(W)*active.integral(w[i]);
     }
   }
   out.add(frozen,frozenmass);out.add(active,activemass);
   return out;
}
struct Records{
 I cL,costU;
 D r,tail,c,mu;
 vector<D> w,g,area;
 Records(I z,I T,I W,I a,I v){
   I level=up(z,U-W);
   I z1=max(level,170*U/100+(v-U)*13/100+z/12-U*15/100);
   I z2=max(level,195*U/100+(v-U)*5/100+z/6-U*30/100);
   I t1=max(U/100,126*U/1000-z/25);
   I t2=max(U/100,66*U/1000-z/50);
   I end1=min(2*U,184*U/100+(v-U)*7/100+z/10-18*U/100);
   I W2=max(22*U/100,33*U/100-(v-U)*9/100);
   I W3=23*U/100;
   auto fr3=compose(183*U/100,U/20,W3,19*U/10);
   auto ac3=compose(201*U/100,U/40,W3,2*U);
   auto fr=compose(z1,t1,W2,end1,fr3,ac3);
   auto ac=compose(z2,t2,W2,2*U,fr3,ac3);
   auto out=compose(z,T,W,a,fr,ac);
   r=out.r;tail=out.tail;
   sort(out.tent.begin(),out.tent.end(),[](auto x,auto y){return x.first.l<y.first.l;});
   for(auto [p,A]:out.tent){
     assert(p.l>=z*(Q/U)&&(p*r).h<=2*Q);
     if(w.empty()||p.l!=w.back().l){
       if(!w.empty())assert(p.l>=w.back().h);
       w.push_back(p);
     } else assert(p.h==w.back().h);
     c=c+A/p;
     mu=mu+A*p/D(2*Q);
   }
   // The last block occurs with the same two schedules down either
   // branch of the first decision. These account for exactly 18 duplicates.
   assert(w.size()==45);
   c=c+tail*r/D(3*Q);
   mu=mu+tail*D(2*Q)/r;
   cL=c.low();costU=out.cost.high();
   for(auto p:w){
     D y=tail*(D(Q)-r*p/D(3*Q));
     for(auto [k,A]:out.tent)y=y+A*(D(Q)-p/k);
     g.push_back(y);
   }
   w.push_back(D(2*Q)/r);g.push_back(tail/D(3*Q));
   area.push_back(D(0));
   for(size_t i=1;i<w.size();i++)
     area.push_back(area.back()+(w[i]-w[i-1])*(g[i]+g[i-1])/D(2*Q));
 }
 I Lag(I x){return (mu+c*convert(x)*convert(x)/D(2*Q)-convert(x)).high();}
 D Psi(I x,int j,int m){
   if(!j)return mu+c*convert(x)*convert(x)/D(2*Q)-convert(x);
   D q(j*Q/m,(j*Q+m-1)/m);
   D left=convert(x),a=D(Q)-c*left,res;
   if(q.l>=a.h)return res;
   res=(w[0]-left)*ramp(a,g[0],q);
   size_t k=0;
   while(k+1<w.size()&&g[k+1].l>=q.h)++k;
   res=res+(area[k]-q*(w[k]-w[0]));
   for(++k;k<w.size();k++){
     if(q.l>=g[k-1].h)return res;
     res=res+(w[k]-w[k-1])*ramp(g[k-1],g[k],q);
   }
   if(q.l>=g.back().h)return res;
   D f=D(Q)-sqrtq(q/g.back());
   return res+w.back()*g.back()*f*f;
 }
};

