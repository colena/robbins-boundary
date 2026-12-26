// Interval and residual policy. Forward arithmetic adapted from our earlier
// independent implementation of the accounting for sinana v1.2.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using u=uint64_t;
using big=unsigned __int128;
using i64=int64_t;
constexpr u Q=1ULL<<52, P=1ULL<<59, A=1ULL<<24;
#define require(b) do {if(__builtin_expect(!(b),0)) {cerr<<"arithmetic or input invariant failed at line "<<__LINE__<<endl;abort();}}while(false)
string show(big x){string s;do{s=char('0'+x%10)+s;x/=10;}while(x);return s;}
u narrow(big x){require((x>>64)==0);return u(x);}
u plus64(u x,u y){require(x<=~u(0)-y);return x+y;}
void credit(big& x,big y){x+=y;require(x>=y);}
u mul(u x,u y){return narrow((big(x)*y+Q-1)>>52);}
u scan(){u t;require(bool(cin>>t));return t;}
int getint(int top){u t=scan();require(t<=u(top));return int(t);}
template<class T>void scanall(T &a){for(auto &x:a)x=scan();}
struct Result {
    big cost=0, prob=0;
    u jobs=0;
    void merge(const Result& b){
        credit(cost,b.cost);credit(prob,b.prob);jobs=plus64(jobs,b.jobs);
    }
};
constexpr int pos(int i){return i<4?5*i:20+7*(i-4);}
constexpr u unit(int i){return 1ULL<<pos(i);}
constexpr int raw(u k,int i){return int((k>>pos(i))&(i<4?31ULL:127ULL));}
int field(u key,int i){
    int a=raw(key,i);
    return i<3 && a>24 ? 1:a;
}
int colorOf(u key,int i){return i<3?max(0,raw(key,i)-24):0;}
int label(u k){return int(k>>55);}
struct Counts {
    u a[9];
    explicit Counts(u k){
        for(int i=0;i<9;i++)a[i]=field(k,i);
    }
    bool capped() const {
       return a[0]>=24||a[1]>=24||a[2]>=24||a[3]>=24||a[4]>=24||
              a[5]>=96||a[6]>=96||a[7]>=96||a[8]>=96;
    }
};
// Coordinate order: mass, low count, low deficit, five active deficits.
struct Row {u key, x[8];};
static_assert(sizeof(Row)==72);
struct Tariff{
    u unitPrice, rate[9], extra[7];
    void load(){
        unitPrice=scan();extra[0]=scan();scanall(rate);
        for(int i=1;i<7;i++)extra[i]=scan();
        big cap=unitPrice;
        for(int i=0;i<9;i++)cap+=big(i<4?31:127)*rate[i];
        for(u t:extra)cap+=t;
        require((cap>>64)==0);
    }
    u fixed(const Counts &n) const{
        u s=unitPrice;for(int j=0;j<9;j++)s+=n.a[j]*rate[j];return s;
    }
    big operator()(const Counts &n,const u*x)const{
        big t=big(x[0])*fixed(n);
        for(int j=0;j<7;j++)t+=big(extra[j])*x[j+1];
        return t;
    }
};
struct Exits{
    Tariff f[24];
    void load(Tariff* r=nullptr){
        f[0].load();if(r) r->load();
        require(scan()==23);
        for(int j=1;j<24;j++)f[j].load();
    }
    big cheapest(const Counts &n,const u*x)const{
        big t=f[0](n,x);
        for(int i=1;i<24;i++) t=min(t,f[i](n,x));
        return t;
    }
};
struct Event{
    u accept, rank, height, reject, cap, offer, weight;
    void load(){
        accept=scan();rank=scan();height=scan();reject=scan();cap=scan();
        offer=scan();weight=scan();
        require(accept<=Q && reject<=Q && rank<=24*Q && height<=30*Q);
    }
};
struct Epoch{
    u exactly, atLeast, another, timeIntegral, lowSlope;
    Tariff restored;
    Exits terminal;
    i64 intercept, zCoeff, nCoeff, score[9], edge[5], width[5];
    void load(){
        exactly=scan();atLeast=scan();another=scan();timeIntegral=scan();lowSlope=scan();
        require(max({exactly,atLeast,another,timeIntegral,lowSlope})<=Q);
        terminal.load(&restored);
        intercept=getint(96*A);zCoeff=getint(A);nCoeff=getint(A);
        for(auto &x:score)x=getint(A);
        for(auto &x:edge)x=getint(10*A);
        for(auto &x:width)x=getint(A);prepare();
    }
    double time, center[9], lower[5], length[5],avg[9], adj[5];
    static double K(double x){return x<=2?1-x/3:4/(3*x*x);}
    double R(double x,double left,double right)const{
        // Rounded pilot regression near indifference, with a bound on extrapolation.
        double y=clamp(x-2.,-.52,.62),l=max(0.,left-1),r=max(0.,3.4-right);
        double f=.053-.045*y+(.195+(y>0?.15:0.))*y*y
                  +.011*l*l+(.027-.076*y)*r+.071*l*y
                  +time*(-.065+.023*time);
        return clamp(.06+(f-.06)/(1.03-.258*y),.016,.155);
    }
    void prepare(){
        time=double(getint(A))/A;
        for(int i=0;i<9;i++){
            avg[i]=double(score[i])/A;
            if(i<5) {
                lower[i]=double(edge[i])/A;length[i]=double(width[i])/A;
                center[i]=lower[i]+length[i]/2;
                adj[i]=K(lower[i])-K(lower[i]+length[i]);
            }else center[i]=double(getint(4*A))/A;
        }
    }
    int decision(double g,int b,int prev,int n,int color,const Counts& counts,
                 double low,double shift)const{
        double a=lower[b], w=length[b], stdprice=g-prev-a+K(a);
        if(stdprice<=-.15)return 0;
        int grid=n<=2?64:1;
        if(stdprice>=n+1.6*w+.21)return (n+1)*grid;
        double left=low,right=4;
        for(int i=b-1;i>=0;i--)if(counts.a[i]){left=center[i];break;}
        for(int i=b+1;i<9;i++)if(counts.a[i]){right=center[i];break;}
        double c=color*.125;
        double offset=g-prev-n*avg[b]+shift;
        auto advantage=[&](int q,double u){
            double x=a+w*u;
            double near=a+w*(c+max(c,u))/2, far=a+w*(1+max(c,u))/2;
            double d=offset+K(x)-x-q+q*K(near)+(n-q)*K(far);
            return d-R(x,q?near:left,q<n?far:right);
        };
        if(n>=3){
            int q=0;
            while(q<=n&&advantage(q,(q+1.)/(n+2))>0)q++;
            return q;
        }
        int q=0;
        while(q<n && advantage(q,1.)>0)q++;
        double l=advantage(q,0.),r=advantage(q,1.);
        if(l<=0)return 64*q;
        if(r>=0)return 64*(q+1);
        double u=l/(l-r);
        u+=advantage(q,u)/(l-r);
        return q*64+clamp(int(64*u+.5),0,64);
    }

};
struct Panel{
    int stage;
    Event tagged[5][7][129];
    int lead,high,retire;
    bool expand;
    u off[6]{}, span[5]{}, edge,resolution, share[9], lowProb, lowHeight;
    u split[97][97]{},poisson[96]{},outside=0,over=0;
    vector<Event> decisions[5][24];
    Exits end,birth;
    Epoch step[10][13];
    void load(){
        lead=getint(100);high=getint(9);expand=getint(1);retire=getint(5);
        require(high>=6 && (!expand||lead==1));
        for(int b=0;b<=retire;b++)off[b]=scan();
        for(int b=0;b<retire;b++)span[b]=scan();
        edge=scan();resolution=scan();require(edge<=2*A && resolution<=100*A);
        for(auto& bin:decisions)for(int n=0;n<24;n++){
            bin[n].resize(1+(1+n)*(n<3?64:1));
            for(auto &d:bin[n])d.load();
        }
        for(auto &a:tagged)for(auto &b:a)for(auto &e:b)e.load();
        scanall(share); for(auto t:share)require(t<=Q);
        lowProb=scan();lowHeight=scan();require(lowProb<=Q && lowHeight<=2*Q);
        if(lead>1)for(int n=0;n<=96;n++)for(int m=0;m<=n;m++){
            split[n][m]=scan();require(split[n][m]<=Q);
        }
        end.load();
        for(auto &line:step)for(auto &e:line)e.load();
        if(expand){birth.load();scanall(poisson);outside=scan();over=scan();}
    }
};
// A cell groups rows of fixed low label and fixed total number of marks.
// At any arrival level, all predecessors of a cell belong to one cell.
int address(u key){
    int count=0;
    for(int j=0;j<9;j++)count+=field(key,j);
    return count*256+label(key);
}
struct alignas(64) Cell {
    vector<Row> data;
    vector<unsigned> idx;
    static u hash(u k) {
        // Intentional reduction modulo 2^64. A collision never merges keys.
        u v=u(big(k)*0xd6e8feb86659fd93ULL);
        return v^(v>>32);
    }
    void reserve(size_t n){
        if(data.capacity()<n)data.reserve(n);
        if(idx.size()>=2*n)return;
        size_t len=bit_ceil(max<size_t>(32,n*2));
        idx.assign(len,0);
        u mask=len-1;
        unsigned i=0;
        for(const Row &r:data){
            u b=hash(r.key)&mask;
            while(idx[b])b=(b+1)&mask;
            idx[b]=++i;
        }
    }
    u *locate(u key){
        if(__builtin_expect(5*data.size()>=3*idx.size(),0))reserve(data.size()+8);
        u mask=idx.size()-1, h=hash(key)&mask;
        for(; idx[h];h=(h+1)&mask) {
            Row &r=data[idx[h]-1]; if(r.key==key)return r.x;
        }
        require(data.size()<100000000);
        if(data.size()==data.capacity())data.reserve(data.size()*4/3+8);
        idx[h]=data.size()+1;
        data.push_back({key,{}});
        return data.back().x;
    }
    void insert(u key,const u*x,u q){
        if(!q)return;
        u *dst=locate(key);
        for(int h=0;h<8;h++)dst[h]=plus64(dst[h],mul(x[h],q));
    }
    void reject(u key,const u*x,const Event &e,int b) {
        if(!e.reject)return;
        u *dst=locate(key);
        u m=min(mul(x[0],e.cap),plus64(mul(x[b+3],e.weight),mul(x[0],e.offer)));
        u v[8];for(int h=0;h<8;h++)v[h]=mul(x[h],e.reject);
        v[b+3]=m;for(int h=0;h<8;h++)dst[h]=plus64(dst[h],v[h]);
    }
};
struct Set {
    vector<unique_ptr<Cell>> c;
    Set():c(800*256){}
    Cell& get(int k){
        require(unsigned(k)<c.size());if(!c[k])c[k]=make_unique<Cell>();
        return *c[k];
    }
    vector<int> jobs() const{
        vector<int> list;
        for(size_t k=0;k<c.size();k++)if(c[k]&&!c[k]->data.empty())list.push_back(k);
        sort(list.begin(),list.end(),[&](int i,int j){return c[i]->data.size()>c[j]->data.size();});
        return list;
    }
    u size() const{
        u n=0;for(auto &x:c)if(x)n+=x->data.size();return n;
    }
};
void propagate(const Cell& incoming, Cell& next, Cell& carry,
               const Panel& B,const Epoch& e,int k,u tau,Result& total){
    total.jobs=incoming.data.size();
    const big cut=big(tau)*Q, rare=big(tau/20)*Q;
    for(const Row &row:incoming.data) {
        const u key=row.key;
        const u *x=row.x;
        const Counts n(key);
        u p=x[0];
        require(p);
        big mass=big(e.atLeast)*p;
        bool full=label(key)==255||n.capped();
        if(full || mass<cut || k==12){
            if(k>0&&!full&&mass>rare){
                carry.insert(key,x,e.exactly);
                credit(total.cost,e.restored(n,x));
                credit(total.prob,big(e.another)*p);
            }else{
                credit(total.cost,e.terminal.cheapest(n,x));
                credit(total.prob,mass);
            }
            continue;
        }
        carry.insert(key,x,e.exactly);
        double g=(double(e.intercept)+double(e.zCoeff)*(double(x[2])/p)
                  -double(e.nCoeff)*(double(x[1])/p))/A;
        double low=x[1] ? clamp(3.*(double(e.nCoeff)-double(e.zCoeff)*(double(x[2])/x[1]))/A,0.,2.) : 0;
        double shifts[5]{};
        for(int j=0;j<9;j++) if(n.a[j]){
            g+=e.avg[j]*n.a[j];
            if(j<5){
                shifts[j]=e.adj[j]*max(0.,.5*n.a[j]-double(x[j+3])/p);
                g-=shifts[j];
            }
        }
        u prob=B.lowProb,base=B.lowProb,xy=B.lowHeight;
        int before=0;
        for(int j=0;j<5;j++){
            const int m=n.a[j];
            if(e.width[j]==0){require(!m&&!B.share[j]&&!x[j+3]);continue;}
            int tag=colorOf(key,j);
            int code=e.decision(g,j,before,m,tag,n,low,shifts[j]);
            const auto &acts=B.decisions[j][m];require(unsigned(code)<acts.size());
            const Event &v=tag?B.tagged[j][tag-1][code]:acts[code];
            prob+=v.accept;
            base+=v.accept*(before+1);
            xy+=v.height;
            // min of the bound with virtual predecessors and the true deficit bound
            u bound=(m==1?(16*v.rank+7-tag)/(8-tag):B.share[j]);
            credit(total.cost,min(big(p)*mul(e.another,v.rank),big(x[3+j])*mul(e.another,bound)));
            int nc=0;
            if(!m && code<64 && code>0 && j<3 && before==0 && !x[1]){
                if(B.stage<2)nc=code/8;
                else if(B.stage<5)nc=2*(code/16);
            }
            u newkey=key+unit(j)*(1+ (nc?23+nc:0))-unit(j)*(tag?23+tag:0);
            next.reject(newkey,x,v,j);
            before+=m;
        }
        for(int j=5;j<9;j++)next.insert(key+unit(j),x,B.share[j]);
        credit(total.prob,big(p)*mul(e.another,prob));
        credit(total.cost,big(p)*plus64(mul(e.another,base),mul(e.timeIntegral,xy)));
        credit(total.cost,big(x[1])*mul(e.another,prob-B.lowProb));
        credit(total.cost,big(x[2])*e.lowSlope);
    }
}
void block(Set &start,const Panel &B,int h,u tau,Result& total) {
    Set carry;
    for(int k=0;k<=12;k++){
        auto live=start.jobs();
        if(live.empty())break;
        vector<Result> res(live.size());
        Set next;
        #pragma omp parallel for schedule(dynamic,1)
        for(int l=0;l<int(live.size());l++){
            int id=live[l];
            auto cell=std::move(start.c[id]);
            // Each destination has one writer, including after a hash collision.
            propagate(*cell,next.get(id+256),carry.get(id),B,B.step[h][k],k,tau,res[l]);
        }
        for(auto &a:res)total.merge(a);
        start=std::move(next);
    }
    require(start.size()==0);
    start=std::move(carry);
}
// Relabel first, but do not merge yet. Rounding of a split is per predecessor.
Row moveLow(const Row &r,const Panel& b,u scale) {
    u nt=0;
    big off=0;
    Row s{};
    const u p=r.x[0];
    u z=plus64(mul(r.x[2],scale),mul(r.x[1],b.off[0]));
    for(int i=0;i<b.retire;i++){
        u n=field(r.key,i);
        nt+=n;off+=big(n)*b.off[i+1];
        z=plus64(z,mul(r.x[i+3],b.span[i]));
    }
    s.x[0]=p;s.x[1]=narrow(big(p)*nt+r.x[1]);
    s.x[2]=plus64(z,mul(p,narrow(off)));
    const big lo=big(s.x[2])*A, hi=big(s.x[1])*b.edge;
    const big div=big(A)*A*p;
    u lab=u(min<big>(255,((hi>lo?hi-lo:0)*b.resolution+div/2)/div));
    s.key=lab<<55;
    int sh=b.lead>0;
    for(int i=b.retire;i<5;i++){
        s.x[3+i-sh]=r.x[i+3];
        s.key+=unit(i-sh)*raw(r.key,i);
    }
    // For a split retain the original first high count in slot 6 as a temporary.
    for(int i=5;i<b.high;i++)s.key+=unit(i-(b.lead==1))*field(r.key,i);
    if(b.lead==1)s.x[7]=narrow((big(p)*field(r.key,5)+1)/2);
    return s;
}
void spread(const Row &r,const Panel& b,u tau,Set& dest,Result &res) {
    u key=r.key,p=r.x[0];
    int id=address(key);
    if(b.lead>1){
        int n=field(key,5);
        require(n<96 && field(key,4)==0);
        Cell &out=dest.get(id);
        Row a=r;
        for(int j=0;j<=n;j++){
            a.x[7]=narrow((big(p)*j+1)/2);
            u k=key-unit(5)*j+unit(4)*j;
            out.insert(k,a.x,b.split[n][j]);
        }
    } else if(!b.expand) {
        dest.get(id).insert(key,r.x,Q);
    } else {
        const Tariff &f=b.birth.f[0];
        const u cost=f.fixed(Counts(key));
        require(!field(key,b.high-1));
        for(int j=0;j<96;j++){
            const u scale=b.poisson[j];
            if(!scale)continue;
            u k=key+unit(b.high-1)*j;
            big m=big(scale)*p;
            if(m>=big(tau/4)*Q){
                dest.get(id+256*j).insert(k,r.x,scale);
            } else {
                credit(res.prob,m);
                if(m<(big(1)<<65)){
                    u c=plus64(cost,narrow(big(j)*f.rate[b.high-1]));
                    credit(res.cost,big(p)*mul(c,scale));
                    for(int h=0;h<7;h++)credit(res.cost,big(r.x[h+1])*mul(f.extra[h],scale));
                } else{
                    u x[8];for(int h=0;h<8;h++)x[h]=mul(r.x[h],scale);
                    credit(res.cost,b.birth.cheapest(Counts(k),x));
                }
            }
        }
        credit(res.prob,big(p)*b.outside);
        credit(res.cost,big(p)*plus64(mul(cost,b.outside),b.over));
        for(int h=0;h<7;h++)credit(res.cost,big(r.x[h+1])*mul(f.extra[h],b.outside));
    }
}
void transformStage(Set &s,const Panel &b,u scale,u tau,bool last,Result& total){
    auto ids=s.jobs();
    vector<vector<Row>> route(256);
    vector<Result> tally(ids.size());
    // The inexpensive classification is sequential. Expensive exits are parallel.
    vector<vector<Row>> queue(ids.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int l=0;l<int(ids.size());l++){
        auto cell=std::move(s.c[ids[l]]);
        auto &res=tally[l];
        for(auto &r:cell->data){
            if(last||r.x[0]<tau){
                credit(res.prob,big(r.x[0])*Q);
                credit(res.cost,b.end.cheapest(Counts(r.key),r.x));
            }else{
                require(b.retire>=1 && field(r.key,5)<96 && field(r.key,4)<24);
                queue[l].push_back(moveLow(r,b,scale));
            }
        }
    }
    for(auto &a:tally)total.merge(a);
    for(auto &v:queue){
        for(auto &x:v)route[label(x.key)].push_back(x);
        vector<Row>().swap(v);
    }
    s=Set();
    vector<int> labels;
    for(int i=0;i<256;i++)if(!route[i].empty())labels.push_back(i);
    sort(labels.begin(),labels.end(),[&](int i,int j){return route[i].size()>route[j].size();});
    vector<Result> sums(256);
    #pragma omp parallel for schedule(dynamic,1)
    for(int l=0;l<int(labels.size());l++){
        int j=labels[l];
        for(auto &r:route[j])spread(r,b,tau,s,sums[j]);
        vector<Row>().swap(route[j]);
    }
    for(auto &a:sums)total.merge(a);
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int limit=argc>=2?stoi(argv[1]):36;
    require(limit>0&&limit<=36);
    double t=omp_get_wtime();
    for(u val:array<u,12>{P,Q,A,64,5,96,12,24,3,36,10,10})require(scan()==val);
    const u cutoff=scan(), ratio=scan();
    require(cutoff>=1200 && ratio<Q);
    Set live;
    u initial[8]={P};
    live.get(0).insert(0,initial,Q);
    Result total;
    for(int j=0;j<limit;j++){
        int divisor=j<3?48:j<6?16:j<9?9:j<13?7:j<17?3:j<22?8:5;
        u tau=cutoff/divisor;
        auto b=make_unique<Panel>();
        b->stage=j;b->load();
        for(int h=0;h<10;h++){
            block(live,*b,h,tau,total);
            if(getenv("DETAIL"))cerr<<j+1<<'.'<<h+1<<' '<<total.jobs<<' '<<live.size()<<' '<<omp_get_wtime()-t<<endl;
        }
        transformStage(live,*b,ratio,tau,j==35,total);
        cout<<j+1<<' '<<live.size()<<' '<<show(total.cost)<<' '<<show(total.prob)<<' '<<total.jobs<<endl;
        cerr<<"stage "<<j+1<<" at "<<omp_get_wtime()-t<<" s, "<<total.jobs<<" visits"<<endl;
    }
    if(limit==36) {
        require(scan()==987654321 && live.size()==0 && total.prob>=big(P)*Q);
        cin>>ws;require(cin.eof());
    }
}
