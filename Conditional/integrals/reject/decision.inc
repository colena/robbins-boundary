// Exact finite search. A node is the subset of sorted words compatible with a
// prefix of threshold answers, together with the next coordinate to test.
struct State{
 int box=-1;
 array<array<int,2>,3> child;
};
struct Search{
 int n,step,top;
 vector<array<int,4>> w;
 vector<State> nodes;
 vector<vector<int>> boxes,plans;
 map<vector<int>,int> index;
 map<pair<int,vector<int>>,int> which;
 int key(const vector<int>&v){
    auto p=index.find(v);if(p!=index.end())return p->second;
    int id=boxes.size();boxes.push_back(v);index[v]=id;return id;
 }
 int visit(int level,const vector<int>&v){
    auto p=which.find({level,v});if(p!=which.end())return p->second;
    State t;
    if(level==n||v.empty())t.box=key(v);
    else for(int cut=1;cut<=3;++cut){
       vector<int> groups[2];
       for(int i:v)groups[w[i][level]>=cut].push_back(i);
       for(int j=0;j<2;j++)t.child[cut-1][j]=visit(level+1,groups[j]);
    }
    int id=nodes.size();nodes.push_back(t);which[{level,v}]=id;return id;
 }
 Search(int k):n(k){
   for(int a=0;a<4;a++)for(int b=a;b<4;b++)for(int c=b;c<(n==2?b+1:4);c++)
     for(int d=c;d<(n==4?4:c+1);d++)w.push_back({a,b,c,d});
   step=w.size();
   vector<int> items(step);iota(items.begin(),items.end(),0);
   top=visit(0,items);assert(top+1==int(nodes.size())&&top<500);
   int count=1;for(int i=0;i<n;i++)count*=3;
   for(int code=0;code<count;code++){
      vector<int> classes[16];
      for(int i=0;i<step;i++){
        int tag=0,t=code;
        for(int j=0;j<n;j++){tag=2*tag+int(w[i][j]>=1+t%3);t/=3;}
        classes[tag].push_back(i);
      }
      vector<int> list;
      for(auto& v:classes)if(!v.empty())list.push_back(index.at(v));
      plans.push_back(list);
   }
 }
};
Search pairtest(2),tripletest(3),fourtest(4);
constexpr int cols=6;
using Result=array<I,cols>;
struct Problem{
 int lines,width,size;V p;
 Problem(int a,int b,int c):lines(a),width(b),size(c),p(lines*width*size){}
 I* start(int i,int j){return p.data()+(i*lines+j)*width;}
 void consider(int i,int off,Search &s,Result &price){
   I best[300];int n=s.boxes.size();assert(n<300);
   fill(best,best+n,500*U);
   I base=500*U;
   for(int j=0;j<lines;j++){
     I* a=start(i,j)+off;
     base=min(base,accumulate(a,a+s.step,0LL));
     for(int k=0;k<n;k++){
       I sum=0;for(int u:s.boxes[k])sum+=a[u];
       best[k]=min(best[k],sum);
     }
   }
   I full=0;
   for(int j=0;j<s.step;j++){
      I b=500*U;for(int t=0;t<lines;t++)b=min(b,start(i,t)[off+j]);full+=b;
   }
   I fixed=base,half=base;
   for(int j=0;j<int(s.plans.size());j++){
     I sum=0;for(int x:s.plans[j])sum+=best[x];
     if(j==int(s.plans.size())/2)half=sum;
     fixed=min(fixed,sum);
   }
   I cost[500];
   for(int j=0;j<=s.top;j++){
      auto &t=s.nodes[j];
      if(t.box>=0)cost[j]=best[t.box];
      else{
         I v=500*U;
         for(auto &a:t.child)v=min(v,cost[a[0]]+cost[a[1]]);
         cost[j]=v;
      }
   }
   I opt=cost[s.top];
   assert(base>=half&&half>=fixed&&fixed>=opt&&opt>=full);
   price[0]+=base;price[1]+=half;
   price[2]+=s.n==4?base:fixed;
   price[3]+=fixed;price[4]+=opt;price[5]+=full;
 }
 Result go(I shift){
   Result s;s.fill(shift);
   for(int i=0;i<size;i++){
      I floor=0;
      for(int k=0;k<width;k++)if(k<5||k>=70){
        I b=500*U;for(int j=0;j<lines;j++)b=min(b,start(i,j)[k]);floor+=b;
      }
      for(I &x:s)x+=floor;
      consider(i,5,pairtest,s);consider(i,15,tripletest,s);consider(i,35,fourtest,s);
   }
   return s;
 }
};
