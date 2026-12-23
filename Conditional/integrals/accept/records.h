// All record offers on the fresh strip. Fixed-point units U.
// A column stores lower bounds on the loss at a rejected record and its
// compensator, grouped to evaluate clipping at a constant in logarithmic time.
constexpr int nt=64;
constexpr I dt=U/nt,dy=U/40;
struct Column{
 V level,prob,total,weighted;
 void add(I a,I b){
   if(!a) return;
   assert(level.empty()||a<=level.back());
   level.push_back(a);prob.push_back(b+(prob.size()?prob.back():0));
   total.push_back(a+(total.size()?total.back():0));
   weighted.push_back(dn(a,b)+(weighted.size()?weighted.back():0));
 }
 I cum(const V&v,int n)const{return n?v[n-1]:0;}
 // Return unweighted upper reserve and weighted lower income, integrated
 // on a rectangle, possibly omitting some leftmost height cells.
 pair<I,I> take(I cap,int skip=0)const{
   int m=level.size();
   if(m<=skip||cap<=0)return {0,0};
   cap=divd(cap,U+up((m-skip)*dy,dt));
   int h=max<int>(skip,lower_bound(level.begin(),level.end(),cap,greater<I>())-level.begin());
   I money=cap*(h-skip)+total.back()-cum(total,h);
   I gain=dn(cap,cum(prob,h)-cum(prob,skip))+weighted.back()-cum(weighted,h);
   return {up(dt,up(dy,money)),dn(dt,dn(dy,gain))};
 }
};
struct Dual{
 I x,theta,d; Column below[nt],above[nt];
 I jmin(I z)const{
   int j=(200*z+U-1)/U;
   return C+max(expd(z),j<=380?kval[j]:0LL);
 }
 Dual(I X,I th,I D):x(X),theta(th),d(D){
   for(int i=0;i<nt;++i){
     I r=U-i*dt;
     I jx=jmin(up(r,x)),ex=expd(up(r,x));
     for(I y=dy;y<=x;y+=dy){
       I z=up(r,y),p=pos(jmin(z)-U-z);
       if(!p)break;
       below[i].add(p,expd(up((i+1)*dt,y)));
     }
     for(I y=x+dy;y<=4*U;y+=dy){
       I z=up(r,y),j=jmin(z),p=pos(j-U-z);
       I a=pos(max(j+ex,jx+expd(z))-2*U-z);
       I b=dn(U-theta,p)+dn(theta,a);
       if(!b)break;
       above[i].add(b,expd(up((i+1)*dt,y)));
     }
   }
 }
 I bound(I M,bool single,I reduction=0)const{
   I d=this->d-reduction;
   // M bounds actual sum of predecessor heights from above.
   I bill=0,small=0,value=0;
   int skip=single?int((M+dy-1)/dy):int(4*U/dy);
   for(int i=nt-1;i>=0;--i){
     I t=(i+1)*dt;
     // W(1-t)-n <= y until crossing the relevant static threshold.
     I y=d+up(t,M);
     if(y>0){
       I s=t-(d<0?divd(-d,M):0);
       I a=divu(U,expd(up(x,s)))-U;
       y=pos(d)+up(pos(d)+divu(M,x),a);
     }
     I big=pos(U-theta-y);
     assert(bill<=big);
     if(y<0&&single){
       auto [v,w]=below[i].take(min(-y-small,big-bill),skip);
       bill+=v;small+=v;value+=w;
       assert(small<=-y&&bill<=big);
     }
     auto [v,w]=above[i].take(big-bill);
     bill+=v;value+=w;
     assert(bill<=big);
   }
   return value;
 }
};
pair<I,I> dual(I T,I n,I x,I d,int m,I theta,I offset,bool exact=false){
 if(!T||!n)return {0,0};
 I M=T+(exact?0:n*(U/m));
 M=((M+dy-1)/dy)*dy;
 bool single=(n==1&&M<x);
 static map<pair<I,I>,unique_ptr<Dual>> grids;
 static map<tuple<I,I,I,bool>,pair<I,I>> cache;
 auto key=make_tuple(x,theta,M,single);
 auto it=cache.find(key);if(it!=cache.end())return it->second;
 auto& g=grids[{x,theta}]; if(!g)g=make_unique<Dual>(x,theta,d-dn(theta,offset));
 I original=g->bound(M,single),gain=original;
 for(int i=1;i<4&&gain;++i){
   I next=g->bound(M,single,gain);
   if(next<=gain)break;
   gain=next;
 }
 return cache[key]={original,gain};
}
