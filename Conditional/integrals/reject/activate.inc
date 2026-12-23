// Old process in the terminal scale. Each row bounds a feasible strategy.
using Trial=array<I,9>;
vector<Trial> plans;
V experiment,savings;
I lowprod(I a,I b){assert(a>=0);return b>=0?dn(a,b):-up(a,-b);}
I rootceil(J n){
    I x=sqrt((long double)n);
    while(J(x)*x<n)x++;
    while(x>0&&J(x-1)*(x-1)>=n)x--;
    return x;
}
struct Scores{
    V b,x,y,z,t;
    vector<J> cred;
    I emax=0;
    void insert(I v,I i,I j,I k,I q){
        if(!v)return;
        I best=0;int id=-1;
        for(int a=0;a<(int)b.size();a++){
          I gain=b[a]+i*x[a]+j*y[a]+k*z[a]+q*t[a];
          if(gain>best){best=gain;id=a;}
        }
        if(id<0)return;
        I f=plans[id][0]-(i*g[0]+j*g[1]+k*g[2]+q*g[3]);
        // Use the independent omitted tail or ignore it.
        I sh=f-pos(bias),net=pos(best-debt);
        int u=experiment.size()-1;
        auto last=[&](I p){return int(lower_bound(experiment.begin(),experiment.end(),p)-experiment.begin());};
        int n=last(f),m=last(f-best),a=last(sh),c=last(sh-net);
        assert(n<=u&&a<=u);
        cred[n]+=J(best)*v;
        for(int d=min(m,c);d<n;d++){
           I b1=best-pos(f-experiment[d]);
           I b2=net-pos(sh-experiment[d]);
           I amount=pos(max(b1,b2));cred[d]+=J(amount)*v;cred[d+1]-=J(amount)*v;
        }
    }
    I g[4],bias,debt;
};
V pois(I l,I w){
    I lo=divd(dn(l-U,w),rem),hi=divu(up(l-U,w),rem);
    V rates(2);rates[1]=lo;
    return fast_dist(rates,hi,200);
}
I unit=U/1000;
V cuts={2000,2500,3100,4100,6000,9000,14000};
void project(I l,I h,array<int,5> a,bool tail){
    I lam=divd(l-U,rem),lamU=divu(l-U,rem),extra=divu(h-l,rem);
    Scores s;
    V p[4];I w[4],base[4];
    for(int j=0;j<4;++j){
        I x=cuts[a[j]]*unit,y=cuts[a[j+1]]*unit;w[j]=y-x;
        p[j]=w[j]?pois(l,w[j]):V{U};
        base[j]=w[j]?divd(pos(4*divd(U,x)/3-(4*divu(U,y)+2)/3),w[j]):0;
        s.g[j]=dn(6*U/10,Kd(y));
    }
    I edge=cuts[a[4]]*unit;
    // .6 K on the discarded independent high region.
    I mean=divd(dn(8*U/10,lam),edge);
    I var=divu(up(64*U/100,lamU),3*dn(edge,dn(edge,edge)));
    I sig=rootceil(J(var)*U);
    s.bias=tail?pos(mean-4*sig):0;
    s.debt=s.bias?(sig+9999)/10000:0;
    for(auto &u:plans){
       I de=4*divd(U,edge)/3-u[2];
       for(int k=a[4];k<6;k++)de-=up((cuts[k+1]-cuts[k])*unit,u[k+3]);
       I bonus=u[0]+lowprod(de<0?lamU:lam,de)-up(extra,pos(u[1]-2*U/3));
       s.b.push_back(bonus);
       I co[4];
       for(int j=0;j<4;j++){
         I total=0;
         for(int k=a[j];k<a[j+1];k++)total+=up((cuts[k+1]-cuts[k])*unit,u[k+3]);
         co[j]=w[j]?base[j]-divu(total,w[j]):0;
       }
       s.x.push_back(co[0]);s.y.push_back(co[1]);s.z.push_back(co[2]);s.t.push_back(co[3]);
    }
    s.cred.resize(experiment.size());
    for(int i=0;i<int(p[0].size());i++)if(p[0][i]){
      for(int j=0;j<int(p[1].size());j++){
        I q=dn(p[0][i],p[1][j]);if(!q)continue;
        for(int k=0;k<int(p[2].size());k++){
          I w=dn(q,p[2][k]);if(!w)continue;
          for(int d=0;d<int(p[3].size());d++)s.insert(dn(w,p[3][d]),i,j,k,d);
        }
      }
    }
    // The constant contributions start at n. Partial ones above must be pointwise.
    for(auto q:s.cred)assert(q>=0);
    I run=0;
    for(int i=0;i<(int)experiment.size();i++){
       run+=I(s.cred[i]/U);
       savings[i]=max(savings[i],run);
    }
}
void freeze(I l,I h){
    if(!experiment.size()){
      for(I x=-20000;x< -5000;x+=500)experiment.push_back(x*unit);
      for(I x=-5000;x< -1500;x+=100)experiment.push_back(x*unit);
      for(I x=-1500;x< -300;x+=25)experiment.push_back(x*unit);
      for(I x=-300;x< -50;x+=5)experiment.push_back(x*unit);
      for(I x=-50;x<=60;x++)experiment.push_back(x*unit);
    }
    savings.assign(experiment.size(),0);
    if(h<=2*U)project(l,h,{0,1,2,3,4},true);
    else if(h<=4*U)project(l,h,{0,2,3,4,4},true);
    else project(l,h,{0,2,3,3,3},true);
    assert(is_sorted(savings.begin(),savings.end())&&savings.back()<U);
}
