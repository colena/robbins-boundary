struct Group{
 I p,level;
 array<I,256> coeff{};
};
using Groups=vector<Group>;
Groups join(const Groups&A,const Groups&B){
 Groups out;out.reserve(A.size()*B.size());
 for(auto &a:A)for(auto &b:B){
    I w=dn(a.p,b.p);if(!w)continue;
    out.emplace_back();
    Group &c=out.back();
    c.p=w;c.level=a.level+b.level;
    for(int t=0;t<(int)plans.size();t++)c.coeff[t]=a.coeff[t]+b.coeff[t];
 }
 return out;
}
Groups marginal(int j,int n,I l){
    I x=cuts[j]*unit,y=cuts[j+1]*unit,w=y-x;
    I base=divd(pos(4*divd(U,x)/3-(4*divu(U,y)+2)/3),w);
    I lam=divd(dn(l-U,w),rem),lamhi=divu(up(l-U,w),rem);
    V rates={0,lam},p=fast_dist(rates,lamhi,560);
    I sd=rootceil(J(lam)*U);
    int d=max(1,int((sd*5+U*(n-1)/2)/(U*(n-1))));
    int first=max(1,int((lam+U/2)/U)-d*(n-2)/2);
    Groups out;int lo=0;
    for(int k=0;k<n&&lo<int(p.size());k++){
        int hi=k==n-1?p.size():min(int(p.size()),first+k*d);
        I pr=0,m=0;
        for(int t=lo;t<hi;t++){pr+=p[t];m+=p[t]*t;}
        if(pr){
           out.emplace_back();
           auto &g=out.back();
           g.p=pr;g.level=lo*dn(6*U/10,Kd(y));
           for(int r=0;r<(int)plans.size();r++){
               J a=J(m)*(base-plans[r][3+j]);
               g.coeff[r]=I((a-(a<0?pr-1:0))/pr);
           }
        }
        lo=hi;
    }
    return out;
}
void expand(I l,I h,array<int,6> n){
    assert(plans.size()<=256);
    Groups p[6];
    for(int j=0;j<6;j++)p[j]=marginal(j,n[j],l);
    Groups first=join(join(p[0],p[1]),p[2]),last=join(join(p[3],p[4]),p[5]);
    I lam=divd(l-U,rem),lamU=divu(l-U,rem),extra=divu(h-l,rem);
    I edge=14*U;
    for(int j=0;j<(int)plans.size();j++){
       auto &u=plans[j];
       I de=4*divd(U,edge)/3-u[2];
       I bonus=u[0]+lowprod(de<0?lamU:lam,de)-up(extra,pos(u[1]-2*U/3));
       for(auto &g:first)g.coeff[j]+=bonus;
    }
    I mean=divd(dn(8*U/10,lam),edge);
    I var=divu(up(64*U/100,lamU),3*dn(edge,dn(edge,edge)));
    I sig=rootceil(J(var)*U);
    I bias=pos(mean-4*sig),debt=bias?(sig+9999)/10000:0;
    vector<J> credit(experiment.size());
    auto locate=[](I p){return int(lower_bound(experiment.begin(),experiment.end(),p)-experiment.begin());};
    for(auto &a:first)for(auto &b:last){
       I prob=dn(a.p,b.p);if(!prob)continue;
       I best=0;int id=-1;
       for(int i=0;i<(int)plans.size();i++){
          I v=a.coeff[i]+b.coeff[i];if(v>best){best=v;id=i;}
       }
       if(id<0)continue;
       I f=plans[id][0]-a.level-b.level;
       I alt=f-bias,net=pos(best-debt);
       int top=locate(f),low=locate(alt-net);
       assert(top<int(experiment.size()));
       credit[top]+=J(best)*prob;
       for(int k=low;k<top;k++){
          I val=max(best-pos(f-experiment[k]),net-pos(alt-experiment[k]));
          J d=J(pos(val))*prob;credit[k]+=d;credit[k+1]-=d;
       }
    }
    J sum=0;
    for(int k=0;k<(int)experiment.size();k++){
        assert(credit[k]>=0);sum+=credit[k];savings[k]=max(savings[k],I(sum/U));
    }
}
