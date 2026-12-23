// For two and three coordinates determine all distinct nonempty boxes generated
// by a single interior cut per position. Also retain unrefined and fine scores.
using Code=array<int,3>;
struct Search{
 vector<vector<int>> boxes,policies;
 vector<Code> cuts;
 int n,step,fine;
 Search(int k):n(k){
   vector<Code> words;
   for(int a=0;a<4;a++)for(int b=a;b<4;b++)for(int c=b;c<(n==2?b+1:4);c++)
      words.push_back({a,b,c});
   step=words.size();
   map<vector<int>,int> index;
   auto emit=[&](Code v){
     vector<vector<int>> entries(1<<n);
     for(int i=0;i<step;i++){
        int tag=0;
        for(int j=0;j<n;j++)tag=2*tag+(words[i][j]<v[j]);
        entries[tag].push_back(i);
     }
     vector<int> ids;
     for(auto &w:entries)if(w.size()){
         if(!index.count(w)){
           int idx=boxes.size();index[w]=idx;boxes.push_back(w);
         }
         ids.push_back(index.at(w));
     }
     cuts.push_back(v);policies.push_back(ids);
   };
   emit({0,0,0});emit({1,0,0});emit({2,0,0});emit({3,0,0});emit({2,2,2});
   for(int i=1;i<=3;i++)for(int j=1;j<=3;j++)for(int r=1;r<=(n==2?1:3);r++)emit({i,j,r});
 }
};
Search pairtest(2),tripletest(3);
constexpr int cols=6;
using Result=array<I,cols>;
struct Problem {
 int lines,width,size;V p;
 Problem(int a,int b,int c):lines(a),width(b),size(c),p(lines*width*size){}
 I* start(int i,int j){return p.data()+(i*lines+j)*width;}
 void consider(int i,int group,int off,Search &s,Result &price){
   I best[256];int n=s.boxes.size();assert(n<256);
   fill(best,best+n,500*U);
   for(int j=0;j<lines;j++){
     I* a=start(i,j)+off;
     for(int k=0;k<n;k++){
       I sum=0;
       for(int u:s.boxes[k])sum+=a[u];
       best[k]=min(best[k],sum);
     }
   }
   I choice[36],full=0;
   for(int k=0;k<int(s.policies.size());k++){
     choice[k]=0;for(int t:s.policies[k])choice[k]+=best[t];
   }
   for(int j=0;j<s.step;j++){
      I b=500*U;for(int t=0;t<lines;t++)b=min(b,start(i,t)[off+j]);full+=b;
   }
   I base=choice[0],single=*min_element(choice+1,choice+4);
   I half=choice[4],opt=*min_element(choice+5,choice+s.policies.size());
   assert(base>=single&&base>=half&&min(half,single)>=opt&&opt>=full);
   price[0]+=base;price[1]+=single;price[2]+=half;
   price[3]+=group==2?opt:single;
   price[4]+=opt;price[5]+=full;
 }
 Result go(I shift){
   Result s;s.fill(shift);
   for(int i=0;i<size;i++){
      I floor=0;
      for(int k=0;k<width;k++)if(k<5||k>=35){
        I b=500*U;for(int j=0;j<lines;j++)b=min(b,start(i,j)[k]);floor+=b;
      }
      for(I &x:s)x+=floor;
      consider(i,2,5,pairtest,s);consider(i,3,15,tripletest,s);
   }
   return s;
 }
};
void store(Problem&task,int t,BandR&a,BandR&b,BandR&c,Mixed&mix){
  Vec work,innerwork;int ix=0;
  for(int j=0;j<2;j++)for(auto&x:a.laws){
    slide(mix.val[j],x.d,work,b.maxend+c.maxend);
    I factor=up(mix.coef[j],x.p),base=up(mix.aff[j],x.p)+up(mix.coef[j],x.mu);
    for(auto &y:b.laws){
       slide(work,y.d,innerwork,c.maxend);
       I A=up(base,y.p)+up(factor,y.mu),B=up(factor,y.p);
       I* val=task.start(ix++,t);
       for(auto &z:c.laws){
          I charge=up(A,z.p)+up(B,z.mu);
          I save=I(inner(innerwork,z.d)*double(U));
          assert(save>=0&&charge>=save&&charge<100*U);
          *val++=charge-save;
       }
    }
  }
  assert(ix==task.size);
}
Result row(I l,I h,I B,int m,int F,int axis,int r){
 assert(m%3==0&&U%(m/3)==0&&U%F==0&&l>=U&&h<=16*U);
 I du=divu(up(B+U,h-l),12*l),dd=divd(dn(B+U,h-l),12*h);
 for(int j=0;j<3;j++)dd=dn(dd,divd(l,h));
 auto chord=[&](I a,I b,I w)->I{
   return (a+b+(a+b>0))/2+up(du,pos(a-b))-dn(dd,pos(b-a))+(up(up(h-l,h-l),w)+5)/6;
 };
 Result tot{};
 int N=7+3*(h/U);
 I v=(l+h)/2;
 for(int part=0;part<2;++part){
   I y=part?2*U:B,end=part?5*U/2:2*U;bool neg=!part;
   auto rc=[&](I x){return chord(latept(l,l,B,x,m,neg),latept(h,h,B,x,m,neg),2*U+divu(B,2*dn(l,l)));};
   I last=rc(y);
   while(y<end){
     I z=min(end,y+U/F),now=rc(z);
     V cuts={z,z+40*U/100,z+115*U/100,z+3*U};
     vector<Neg> lows;
     for(I t:{l,h})for(I x:{y,z})lows.emplace_back(l,t,B,y,x,m);
     I err=0;
     #include "menu.inc"
     vector<Records*> rules;
     for(int num:ids)if(library.count({z,num}))rules.push_back(&library.at({z,num}));
     assert(rules.size()>0);
     int i0=axis==0?1:0,i1=3-axis-i0;
     int cap[3]={4,5,6};
     if(l>=2*U){cap[1]=6;cap[2]=9;}
     if(l>=4*U){cap[0]=6;cap[1]=9;cap[2]=13;}
     if(l>=8*U){cap[0]=8;cap[1]=13;cap[2]=20;}
     Problem task(rules.size(),35+cap[axis]-3,2*(cap[i0]+2)*(cap[i1]+2));
     int used=0;
     for(auto g:rules){
        Grid cell(g,y,z,m,cuts);
        BandR a(cell,g,cuts,i0,l,cap[i0],false),b(cell,g,cuts,i1,l,cap[i1],false),c(cell,g,cuts,axis,l,cap[axis],true);
        assert(int(c.laws.size())==task.width);
        Mixed law(a.maxend+b.maxend+c.maxend);
        int j=0;
        for(I t:{l,h}){
          Tail tail(*g,t,m,r);
          for(int d:{0,1}){
            law.update(cell,t,l,d,lows[j],N,tail,t==l?U/2+du:U/2-dd);j++;
          }
        }
        store(task,used++,a,b,c,law);
        err=max(err,max(up(y-divd(B,h),cell.lag[0]),up(z-divd(B,h),cell.lag[1])));
     }
     I shift=2*chord(0,0,divu(B,2*dn(l,l))+err);
     if(neg)for(I x:{y,z})shift+=chord(-refmean(l,x),-refmean(h,x),0);
     auto choice=task.go(shift);
     for(int i=0;i<cols;i++){
       I a=min(now+last,choice[i]);
       tot[i]+=a<0?-dn(z-y,-a)/2:(up(z-y,a)+1)/2;
     }
     last=now;y=z;
   }
 }
 return tot;
}
int main(){
 static_assert(numeric_limits<double>::is_iec559);
 int status=fesetround(FE_DOWNWARD);
 assert(!status&&fegetround()==FE_DOWNWARD);
 volatile double a=1.,b=10.;double c=a/b;assert(c<0.1);
 load("../shared/conditional.txt",15,0);load("../shared/plans.txt",16,50);load("../shared/deep.txt",15,100);
 int k;cin>>k;while(k--){Band p;cin>>p.l>>p.h>>p.B;bands.push_back(p);}
 I l,h,B;int m,F,i,r;
 while(cin>>l>>h>>B>>m>>F>>i>>r){
    auto t=row(l,h,B,m,F,i,r);
    assert(t[0]>=max(t[1],t[2])&&t[1]>=t[3]&&min(t[2],t[3])>=t[4]&&t[4]>=t[5]);
    cout<<l<<' '<<h<<' '<<B;for(auto v:t)cout<<' '<<v;
    cout<<endl;
 }
}
