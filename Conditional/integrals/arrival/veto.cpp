#ifdef NDEBUG
#error Assertions required
#endif
#include "../shared/kernel.hpp"
const I r0=28*U/100,C0=2303160000000LL;
const int M=800;
const I step=U/M;
I freshbonus(I base,I w){
 I loss=up(w,19451141842LL)+2489327263LL;
 return pos(base-C0-loss);
}
I ratiolow(I q){
  return q<=4*U?77*U/100:q<=5*U?75*U/100:q<=6*U?70*U/100:68*U/100;
}
struct Item {
 I bonus;
 I terminal;
 vector<pair<I,I>> points;
 I g(I p)const{
    I a=up(p,r0);
    I b=a<=2*U?U-up(369*U/1000,a):dn(ratiolow(a),Kd(a));
    I ans=dn(terminal,b);
    for(auto [t,v]:points)if(t>p)ans+=dn(v,divd(t-p,t));
    return ans;
 }
};
map<pair<I,int>,Item> library;
int tested=0;
void load(string name,int last,int shift){
 ifstream in(name); I z,l,h,a,b;int id;
 while(in>>z>>id>>l>>h>>a>>b){
    Item it{freshbonus(l/10000,(b+9999)/10000),a/10000,{}};
    I slope=divu(up((b+9999)/10000,r0),3*U);
    for(int j=0;j<=last;j++){I w;in>>w>>l>>h;assert(in&&w%10000==0&&w/10000>=z&&w/10000<=69*U/10);
      it.points.emplace_back(w/10000,l/10000);
      slope+=divu((h+9999)/10000,w/10000);
    }
    assert(library.emplace(make_pair(z,id+shift),it).second);
    if(z==2*U||z==21*U/10||z==22*U/10||z==235*U/100){
      ++tested;
      assert(slope<=369*U/1000);
      auto ratio=[&](I q){
         I v=dn(it.terminal,pos(U-(up(r0,q)+2)/3));
         for(auto [w,m]:it.points)if(w>q)v+=dn(m,divd(w-q,w));
         assert(v>=up(ratiolow(q),Ku(q)));
      };
      for(auto [w,m]:it.points)ratio(w);
      ratio(2*U);ratio(4*U);ratio(5*U);ratio(6*U);
      assert(it.terminal>=up(68*U/100,dn(r0,r0)));
    }
 }
 assert(in.eof());
}
I reflow(I p){
  I a=up(r0,p),b=a<=2*U?U-up(369*U/1000,a):dn(ratiolow(a),Kd(a));
  return pos(Kd(p)-up(dn(r0,r0),pos(Ku(dn(r0,p))-b)));
}
struct group{I mass,charge; int index;};
constexpr I endH=16*U;
struct Cell{
 I z, intercept, minmark, tailcoef, rebate;
 vector<group> jumps;
 Cell(I z,vector<int> ids):z(z){
   vector<Item*> act;
   for(auto i:ids)if(library.count({z,i}))act.push_back(&library.at({z,i}));
   assert(!act.empty());
   I extra=freshbonus(7*U/3,dn(r0,r0));
   minmark=reflow(z)+extra;
   for(auto u:act)minmark=min(minmark,u->g(z)+u->bonus);
   rebate=pos(reflow(z)-extra);
   intercept=C0+minmark-U-z;
   const I delta=max(4*U/1000-intercept,1LL);
   assert(delta>0);
   auto tail=[&](I p){
      auto term=[&](I base,I curr){
         I di=delta+minmark-base;
         return di<=0?U:min(U,I(J(delta)*curr/di));
      };
      I a=term(reflow(z)+extra,reflow(p));
      for(auto u:act)a=min(a,term(u->g(z)+u->bonus,u->g(p)));
      return a;
   };
   tailcoef=68*divd(tail(endH),Ku(endH))/75;
   assert(tailcoef>0);
   for(I p=z;p<endH;){
      I b=min(endH,p+U/100);
      int k=tail(b)/step;
      assert(k<=M); if(k==0){ throw runtime_error("empty"); }
      if(jumps.empty()||jumps.back().index!=k)jumps.push_back({0,0,k});
      jumps.back().mass+=b-p;
      jumps.back().charge+=up(b-p,Ku(p));
      p=b;
   }
 }
};
struct Weight{I p,t;};
constexpr int lim=M*9/10;
vector<Weight> compound(Cell& c,I l,I h){
    I L=dn(l-U,endH-c.z),H=up(h-U,endH-c.z);
    vector<Weight> prob(lim+1);
    struct block{int j; I low,high,bill;};
    vector<block> w;
    for(auto g:c.jumps)w.push_back({g.index,g.index*dn(l-U,g.mass),g.index*up(h-U,g.mass),up(h-U,g.charge)});
    reverse(w.begin(),w.end());for(size_t k=1;k<w.size();k++)assert(w[k-1].j<w[k].j);
    auto p0=[](I a){
        D x=convert(a);int j=0;
        while(x.h>4*Q){x=x/D(2*Q);++j;}
        D f=expneg(x);while(j--)f=f*f;
        return f;
    };
    V low(lim+1),high(lim+1);
    low[0]=p0(H).l;high[0]=p0(L).h;
    for(int k=0;k<=lim;++k){
       J a=0,b=0,m=0;
       if(k){
         for(auto t:w){
            if(t.j>k)break;
            a+=J(t.low)*low[k-t.j];b+=J(t.high)*high[k-t.j];m+=J(t.bill)*high[k-t.j];
         }
         I den=I(k)*U;
         b=min(b,J(den)*Q);
         low[k]=I(a/den);high[k]=I((b+den-1)/den);
       }
       prob[k]={low[k]/10000,I((m+Q-1)/Q)};
    }
    return prob;
}

// Retain a second lattice from 16 to 80 and a residual independent Poisson integral.
struct OldTail {
 static constexpr int R=20000,top=6000;
 I rate,mean,var2;
 V p;
 OldTail(I nu):rate(nu),mean(nu/60),var2(divu(nu,432000*U)),p(top+1){
    I end=80*U,a=16*U;V w(110,0);
    while(a<end){
       I b=a+U/100;
       I j=R*Kd(b)/U; assert(j>0&&j<I(w.size()));
       w[j]+=dn(b-a,rate);a=b;
    }
    D x=convert(64*rate);int h=0;while(x.h>4*Q){x=x/D(2*Q);h++;}
    D f=expneg(x);while(h--)f=f*f;
    V y(top+1);y[0]=f.h;
    // directed upper recursion using exact bin width 1/100
    V wup(110,0);
    for(I a=16*U;a<end;a+=U/100) wup[R*Kd(a+U/100)/U]+=up(U/100,rate);
    for(I k=1;k<=top;++k){
       J t=0;
       for(I j=1;j<=k&&j<I(wup.size());++j)t+=J(y[k-j])*(wup[j]*j);
       y[k]=min(Q,I((t+k*U-1)/(k*U)));
    }
    p[0]=U;
    J total=0;
    for(I j=1;j<=top;++j){
       total+=y[j-1];
       p[j]=pos(U-I((total+9999)/10000));
    }
 }
 I prob(I target)const{
    if(!target)return U;
    auto get=[&](I s){
       I k=(R*pos(target-s)+U-1)/U;
       return k<=top?p[k]:0LL;
    };
    I ans=get(0);
    if(var2){
       for(I j:{25,50,65,75,80,85,90}){
          I d=mean*j/100;
          ans=max(ans,dn(get(d),pos(U-expu(divd(dn(mean-d,mean-d),var2)))));
       }
    }
    return ans;
 }
};
struct Piece {I p,a,b;};
vector<Piece> offer(I y,I z,I per,I mark,int times,I d){
  vector<Piece> v;
  for(int i=0;i<times/2;++i){
    I t=(i+1)*U/times,r=U-t;
    I rebate=2*U;
    if(up(U-i*U/times,z)>2*U){
       I len=pos(y-divu(2*U,r));
       rebate=min(rebate,divd(dn(mark,len),per));
       if(!rebate)continue;
    }
    I q=dn(r,y);
    I fixed=2*U+q-(7*U+2)/3-2*Ku(q);
    I factor=divu(U,dn(r,r));
    
    I fresh=up(up(t,factor),divu(4*U,3*d));
    if(fixed<=fresh)continue;
    I prob=dn(U/times,expd(up(d,t)));
    I mean=dn(t-U/times,d-z);
    I cost=up(factor,divu(4*U,3*dn(z,d)));
    for(I n=0;n<=5 && fixed>fresh+n*cost && prob;n++){
      v.push_back({prob,min(fixed-fresh-n*cost,rebate),factor});
      prob=dn(prob,mean)/(n+1);
    }
  }
  return v;
}
I calculate(Cell& c,I l,I h,I y,int sub,int times){
  I z=c.z;
  static unique_ptr<OldTail> ext;
  if(!ext||ext->rate!=l-U)ext=make_unique<OldTail>(l-U);
  assert((z-y)%(2*sub)==0&&U%times==0);
  auto law=compound(c,l,l);
  I voidprob=expd(lowint(h,0,z).q2);
  I tail=up(l-U,divu(4*U,3*endH)),other=up(h-l,divu(4*U,3*z)),total=0;
  I var2=divu(l-U,3456*U); // 32/(27*16^3)
  I mean=(l-U)/12;
  for(int i=0;i<sub;i++){
     I a=y+i*((z-y)/sub),b=a+(z-y)/sub;
     I best=0;
     for(I d:{5*U}){
     auto g=offer(a,z,z-a,c.rebate,times,d);
     I area=0;
     for(auto t:g)area+=up(t.p,t.a);
     I cap=up(area,z-a);
     assert(cap<=4*U/1000);
     

     I sum=0;
     vector<tuple<I,I,I>> ratio;
     for(int k=0;k<=lim;k++){
        if(!law[k].p)continue;
        auto [p,m]=law[k];
        I gap=pos(cap-(c.intercept+z-b+k*step));
        I prob=U;
        if(gap){
           if(!var2)continue;
           I delta=pos(mean-divu(gap,c.tailcoef));
           prob=max(ext->prob(divu(gap,c.tailcoef)),pos(U-expu(divd(dn(delta,delta),var2))));
        }
        I weight=dn(prob,p);
        I price=up(prob,m+up(other,p))+up(tail,p);
        if(!weight||price>2*weight)continue;
        ratio.emplace_back(divu(price,weight),weight,price);
     }
     sort(ratio.begin(),ratio.end());
     vector<I> pfx(1),pfxm(1),slopes;
     for(auto [r,p,price]:ratio){
        slopes.push_back(r);
        pfx.push_back(pfx.back()+p);pfxm.push_back(pfxm.back()+price);
     }
     for(auto t:g){
       int k=upper_bound(slopes.begin(), slopes.end(),divd(t.a,t.b))-slopes.begin();
       sum+=dn(t.p,pos(dn(t.a,pfx[k])-up(t.b,pfxm[k])));
     }
     assert(up(sum,z-a)<=cap);
     best=max(best,sum);}
     total+=dn(dn(best,z-(a+b)/2),b-a);
    }
    return dn(total,voidprob);
}
int main(){
 string root="../shared/";
 load(root+"conditional.txt",15,0);
 load(root+"plans.txt",16,50);
 load(root+"deep.txt",15,100);assert(tested==274);
 int n;cin>>n;while(n--){Band p;cin>>p.l>>p.h>>p.B;bands.push_back(p);}
 map<pair<vector<int>,I>,Cell> cache;
 I l,h,B;int F;
 while(cin>>l>>h>>B>>F){
   I v=(l+h)/2;
   I a=0,b=0;
   for(int phase=0;phase<2;phase++){
     I y=phase?2*U:B,end=phase?5*U/2:2*U;
     while(y<end){
        I z=min(end,y+U/F);
        #include "../shared/menu.inc"
        auto &c=cache.try_emplace({ids,z},z,ids).first->second;
        I gain=calculate(c,l,h,y,4,320);
        (phase?b:a)+=gain;y=z;
     }
   }
   cout<<l<<" "<<h<<" "<<B<<" "<<a<<" "<<b<<endl;
 }
}
