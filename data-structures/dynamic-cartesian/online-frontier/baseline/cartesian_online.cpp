// Dynamic Cartesian tree, arbitrary point priority/payload replacement, online intervals.
// Fixed positions, min-heap with ties broken by the permanent position ID.
// C++17; implementation of the cross-blocker and the fixed-position graded seams.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using i64 = long long;
// The same data structure can recurse down to individual positions for exhaustive tests.
#ifdef EVERY_SEAM
constexpr int BASE=1,MIN_SCALE=0;
#else
constexpr int BASE=12,MIN_SCALE=3;
#endif
const int nil = -1, INF = 1000000000;

struct Item { i64 key, val; };
struct WeightMIS {
    static constexpr i64 bot = -(1LL<<60);
    struct S { i64 m=0,f=0; bool operator==(const S& b) const{return m==b.m&&f==b.f;} };
    struct A { i64 a=0,b=bot,c=bot,d=0; bool operator==(const A& x) const{return a==x.a&&b==x.b&&c==x.c&&d==x.d;} };
    static i64 plus(i64 a,i64 b) {return a==bot||b==bot?bot:a+b;}
    static S empty(){return {};}
    static A id(){return {};}
    static S node(const Item& q,S l,S r){return {max(l.m+r.m,q.val+l.f+r.f),l.m+r.m};}
    static A lift(const Item& q,int /*dir*/,S off){return {off.m,q.val+off.f,off.m,bot};}
    static S apply(A u,S s){return {max(plus(u.a,s.m),plus(u.b,s.f)),max(plus(u.c,s.m),plus(u.d,s.f))};}
    static A cat(A u,A v){
        return {max(plus(u.a,v.a),plus(u.b,v.c)),max(plus(u.a,v.b),plus(u.b,v.d)),
                max(plus(u.c,v.a),plus(u.d,v.c)),max(plus(u.c,v.b),plus(u.d,v.d))};
    }
};
struct Automaton {
    static constexpr int K=6;
    using S=unsigned char;
    using A=array<S,K>;
    static inline S table[16][K][K];
    static S empty(){return 0;}
    static S node(const Item& q,S l,S r){return table[(unsigned)q.val%16][l][r];}
    static A id(){A z{};for(int i=0;i<K;i++)z[i]=i;return z;}
    static A lift(const Item& q,int d,S o){
        A z{};for(int i=0;i<K;i++)z[i]=d?node(q,i,o):node(q,o,i);return z;
    }
    static S apply(const A& a,S s){return a[s];}
    static A cat(const A& a,const A& b){A z{};for(int i=0;i<K;i++)z[i]=a[b[i]];return z;}
};
static long long nopen=0,nclose=0,npaint=0,npure=0,ndual=0,nmove=0;
template<class DP> struct Dynamic {
    using S=typename DP::S; using A=typename DP::A;
    vector<Item> data;
    int n;
    bool lessKey(int x,int y)const{
        return data[x].key!=data[y].key ? data[x].key<data[y].key : x<y;
    }
    int least(int x,int y) const {return y<0 || (x>=0&&lessKey(x,y))?x:y;}
    S brute(int l,int r) const { // [l,r)
        if(l>=r)return DP::empty();
        int x=l;
        for(int i=l+1;i<r;i++)x=least(x,i);
        return DP::node(data[x],brute(l,x),brute(x+1,r));
    }
    int levels = 0;
    struct Window {
        Dynamic& T;
        int m,wl,wr,P,H,B;
        int root=nil;
        int side(int x) const {return x>=m;}
        int coord(int x)const{return x<m?x-wl:wr-1-x;}
        int position(int d,int c)const{return d?wr-1-c:wl+c;}
        int len(int d)const{return d?wr-m:m-wl;}
        bool lt(int x,int y) const {return T.lessKey(x,y);}
        int mn(int x,int y) const {return T.least(x,y);}
        struct Node {
            int l=nil,r=nil,h=1,lev=0;
            unsigned qual=0;
            int pen=0;
            array<int,2> mx={-1,-1},cnt={INF,INF},tag={0,0};
            A own=DP::id();
            array<A,4> prod;
        };
        vector<Node> a;
        Node& u(int x){assert(wl<=x&&x<wr);return a[x-wl];}
        const Node& u(int x) const {assert(wl<=x&&x<wr);return a[x-wl];}
        int ht(int x,int t)const{return x<0||u(x).lev!=t?0:u(x).h;}
        int mx(int x,int d)const{return x<0?-1:u(x).mx[d];}
        int cnt(int x,int d)const{return x<0?INF:u(x).cnt[d];}
        A prod(int x,int mask)const{return x<0||mask==0?DP::id():u(x).prod[mask];}
        void add(int x,int d,int z) {
            if(x<0||!z||mx(x,d)<0)return;
            auto& v=u(x); v.cnt[d]+=z;v.tag[d]+=z;
            assert(v.cnt[d]>=0);
        }
        void push(int x){
            auto& v=u(x);
            for(int d=0;d<2;d++)if(int z=v.tag[d]){
                add(v.l,d,z);add(v.r,d,z);
                if(side(x)==d){v.pen+=z;assert(v.pen>=0);}
                v.tag[d]=0;
            }
        }
        void pull(int x){
            auto& v=u(x);assert(!v.tag[0]&&!v.tag[1]);
            const int l=v.l,r=v.r,b=side(x);
            v.h=1+max(ht(l,v.lev),ht(r,v.lev));
            int ml=0,mr=0;
            for(int d=0;d<2;d++){
                v.mx[d]=max({mx(l,d),mx(r,d),d==b?coord(x):-1});
                v.cnt[d]=min({cnt(l,d),cnt(r,d),d==b?v.pen:INF});
                if(cnt(l,d)==v.cnt[d]&&v.cnt[d]!=INF)ml|=1<<d;
                if(cnt(r,d)==v.cnt[d]&&v.cnt[d]!=INF)mr|=1<<d;
            }
            const int me=v.pen==v.cnt[b]?(1<<b):0;
            v.prod[0]=DP::id();
            for(int mask=1;mask<4;mask++){
                A z=prod(l,mask&ml);
                if(mask&me)z=DP::cat(z,v.own);
                v.prod[mask]=DP::cat(z,prod(r,mask&mr));
            }
        }
        // Paint only color d before the first raw coordinate strictly greater than c.
        void paint(int x,int d,int c,int delta) {
            if(c<0||x<0||mx(x,d)<0)return;
            ++npaint;
            if(mx(x,d)<=c){add(x,d,delta);return;}
            push(x);auto& v=u(x);
            if(mx(v.l,d)>c)paint(v.l,d,c,delta);
            else {
                add(v.l,d,delta);
                if(side(x)!=d || coord(x)<=c) {
                    if(side(x)==d){v.pen+=delta;assert(v.pen>=0);}
                    paint(v.r,d,c,delta);
                }
            }
            pull(x);
        }
        // A raw ternary node stands for (left, point, right).
        void cross(int l,int x,int r,int delta) {
            int b=side(x);
            if(mx(l,b)>=coord(x))u(x).pen+=delta;
            for(int d=0;d<2;d++)paint(r,d,max(mx(l,d),b==d?coord(x):-1),delta);
        }
        pair<int,int> open(int x) {
            ++nopen;push(x);auto& v=u(x);
            int l=v.l,r=v.r; cross(l,x,r,-1);
            assert(v.pen==0);v.l=v.r=nil;pull(x);
            return {l,r};
        }
        int close(int l,int x,int r){
            ++nclose;auto& v=u(x);assert(v.l<0&&v.r<0&&v.pen==0&&!v.tag[0]&&!v.tag[1]);
            v.l=l;v.r=r;cross(l,x,r,+1);pull(x);return x;
        }
        // Each local AVL treats all lower-level roots as gap leaves of height zero.
        int balance(int l,int x,int r) {
            const int t=u(x).lev;
            int b=ht(l,t)-ht(r,t);assert(-2<=b&&b<=2);
            if(b==2){
                auto [ll,lr]=open(l);
                if(ht(ll,t)>=ht(lr,t))return close(ll,l,close(lr,x,r));
                auto [a0,a1]=open(lr);
                int z=close(ll,l,a0),w=close(a1,x,r);return close(z,lr,w);
            }
            if(b==-2){
                auto [rl,rr]=open(r);
                if(ht(rr,t)>=ht(rl,t))return close(close(l,x,rl),r,rr);
                auto [a0,a1]=open(rl);
                int z=close(l,x,a0),w=close(a1,r,rr);return close(z,rl,w);
            }
            return close(l,x,r);
        }
        int join3(int l,int x,int r) {
            const int t=u(x).lev;
            assert((l<0||u(l).lev>=t)&&(r<0||u(r).lev>=t));
            if(ht(l,t)>ht(r,t)+1){
                auto [a,b]=open(l);int z=join3(b,x,r);return balance(a,l,z);
            }
            if(ht(r,t)>ht(l,t)+1){
                auto [a,b]=open(r);int z=join3(l,x,a);return balance(z,r,b);
            }
            return close(l,x,r);
        }
        pair<int,int> splitAt(int v,int x){
            assert(v>=0&&u(v).lev==u(x).lev);
            auto [l,r]=open(v);
            if(v==x)return {l,r};
            if(lt(x,v)){auto [a,b]=splitAt(l,x);return {a,join3(b,v,r)};}
            auto [a,b]=splitAt(r,x);return {join3(l,v,a),b};
        }
        tuple<int,int,int> popRight(int v,int t) {
            assert(ht(v,t));auto [l,r]=open(v);
            if(!ht(r,t))return {l,v,r};
            auto [a,b,c]=popRight(r,t);return {balance(l,v,a),b,c};
        }
        // Promote x to level t by splitting the old, next-level gap that contains x.
        int promote(int v,int x,int t){
            assert(v>=0);
            if(u(v).lev>t){
                assert(u(v).lev==t+1);auto [l,r]=splitAt(v,x);
                u(x).lev=t;return close(l,x,r);
            }
            auto [l,r]=open(v);
            if(lt(x,v))l=promote(l,x,t);else r=promote(r,x,t);
            return balance(l,v,r);
        }
        int intoFirstGap(int r,int gap,int x,int t) {
            if(!ht(r,t))return join3(gap,x,r);
            auto [a,b]=open(r);
            return close(intoFirstGap(a,gap,x,t),r,b);
        }
        int demote(int v,int x) {
            assert(v>=0);auto [l,r]=open(v);
            if(v!=x){
                if(lt(x,v))l=demote(l,x);else r=demote(r,x);
                return balance(l,v,r);
            }
            const int t=u(x).lev;assert(t<B);u(x).lev=t+1;
            if(!ht(l,t))return intoFirstGap(r,l,x,t);
            auto [a,y,g]=popRight(l,t);
            int z=intoFirstGap(r,g,x,t);
            return join3(a,y,z);
        }
        int insertBottom(int v,int x){
            if(v<0){assert(u(x).lev==B);pull(x);return x;}
            auto [l,r]=open(v);
            if(lt(x,v))l=insertBottom(l,x);else r=insertBottom(r,x);
            return balance(l,v,r);
        }
        int eraseBottom(int v,int x){
            assert(v>=0);auto [l,r]=open(v);
            if(v==x){
                assert(u(x).lev==B);
                if(l<0)return r;
                if(r<0)return l;
                auto [a,y,g]=popRight(l,B);assert(g<0);
                return join3(a,y,r);
            }
            if(lt(x,v))l=eraseBottom(l,x);else r=eraseBottom(r,x);
            return balance(l,v,r);
        }
        void moveTo(int x,int t){
            while(u(x).lev>t){++nmove;root=promote(root,x,u(x).lev-1);}
            while(u(x).lev<t){++nmove;root=demote(root,x);}
        }
        int desired(int x) const {return __builtin_ctz(u(x).qual|(1U<<B));}
        void writeAction(int v,int x,const A& z) {
            assert(v>=0);++npure;push(v);
            if(v==x)u(v).own=z;
            else writeAction(lt(x,v)?u(v).l:u(v).r,x,z);
            pull(v);
        }
        // Query on the original visible string; never restart record comparisons.
        A vis(int x,int mask) const {
            if(x<0)return DP::id();
            return prod(x,mask&((cnt(x,0)==0)|((cnt(x,1)==0)<<1)));
        }
        A singleton(int x,int mask) const {
            return u(x).pen==0&&(mask&(1<<side(x)))?u(x).own:DP::id();
        }
        A suffix(int v,int x,int mask){
            assert(v>=0);push(v);auto& z=u(v);
            if(v==x)return vis(z.r,mask);
            if(lt(v,x))return suffix(z.r,x,mask);
            return DP::cat(suffix(z.l,x,mask),DP::cat(singleton(v,mask),vis(z.r,mask)));
        }
        A prefix(int v,int x,int mask){
            assert(v>=0);push(v);auto& z=u(v);
            if(v==x)return vis(z.l,mask);
            if(lt(x,v))return prefix(z.l,x,mask);
            return DP::cat(DP::cat(vis(z.l,mask),singleton(v,mask)),prefix(z.r,x,mask));
        }
        A between(int v,int x,int y,int mask){
            assert(v>=0&&lt(x,y));push(v);auto& z=u(v);
            if(v==x)return prefix(z.r,y,mask);
            if(v==y)return suffix(z.l,x,mask);
            if(lt(v,x))return between(z.r,x,y,mask);
            if(lt(y,v))return between(z.l,x,y,mask);
            return DP::cat(suffix(z.l,x,mask),DP::cat(singleton(v,mask),prefix(z.r,y,mask)));
        }
        int winner(int d,int at)const{
            int v=root;if(mx(v,d)<at)return -1;
            for(;;){
                if(mx(u(v).l,d)>=at)v=u(v).l;
                else if(side(v)==d&&coord(v)>=at)return v;
                else v=u(v).r;
                assert(v>=0);
            }
        }

        // Position trees, each indexed from its outer boundary toward the seam.
        array<vector<int>,2> ps;
        array<vector<int>,2> topCuts;
        vector<int> special,order;
        int rangeMin(int d,int l,int r)const{
            int x=-1;
            for(l+=P,r+=P;l<r;l>>=1,r>>=1){
                if(l&1)x=mn(x,ps[d][l++]);
                if(r&1)x=mn(x,ps[d][--r]);
            }
            return x;
        }
        int predecessor(int x)const{
            int d=side(x),v=P+coord(x);
            const auto& p=ps[d];
            while(v>1){
                if((v&1)&&p[v-1]>=0&&lt(p[v-1],x)){
                    --v;
                    while(v<P){
                        v=v*2+1;
                        if(p[v]<0||!lt(p[v],x))--v;
                    }
                    return p[v];
                }
                v>>=1;
            }
            return -1;
        }
        void newSpecial() {
            special.clear();
            for(int d=0;d<2;d++)for(int c:topCuts[d]){
                int g=rangeMin(d,c,len(d));
                if(g>=0){
                    special.push_back(g);
                    int y=rangeMin(d,coord(g)+1,len(d));
                    if(y>=0)special.push_back(y);
                }
            }
            for(int x:special)u(x).qual|=1U;
        }
        Window(Dynamic& t,int i,int mid):T(t),m(mid) {
            H=i; P=1<<i; int R=P;
            B=1;while((1<<(B-1))<=H/2)B++;
            wl=max(0,m-R);wr=min(T.n,m+R);a.resize(wr-wl);
            for(auto& q:ps)q.assign(2*P,-1);
            for(int x=wl;x<wr;x++){
                u(x).lev=B;ps[side(x)][P+coord(x)]=x;
            }
            for(int d=0;d<2;d++){
                auto& p=ps[d];
                for(int y=P-1;y;y--)p[y]=mn(p[2*y],p[2*y+1]);
                for(int k=1;k<B;k++){
                    int f=1<<(1<<(k-1));
                    for(int y=f;y<2*f;y++)if(p[y]>=0)u(p[y]).qual|=1U<<k;
                }
                vector<pair<int,S>> stack;
                for(int z=0;z<len(d);z++){
                    int x=position(d,z);S cur=DP::empty();
                    while(!stack.empty()&&lt(x,stack.back().first)){
                        auto [q,off]=stack.back();stack.pop_back();
                        cur=d?DP::node(T.data[q],cur,off):DP::node(T.data[q],off,cur);
                    }
                    u(x).own=DP::lift(T.data[x],d,stack.empty()?DP::empty():cur);
                    stack.emplace_back(x,cur);
                }
            }
            topCuts[0]={0};topCuts[1]={0};newSpecial();
        }
        int initial(int l,int r){
            if(l>=r)return -1;
            int k=(l+r)/2;
            int x=order[k],a0=initial(l,k),a1=initial(k+1,r);
            return close(a0,x,a1);
        }
        void build(){
            assert((int)order.size()==wr-wl);
            root=initial(0,order.size());
            for(int q=wl;q<wr;q++)moveTo(q,desired(q));
            vector<int>().swap(order);
        }
        void detach(int x){
            moveTo(x,B);root=eraseBottom(root,x);
        }
        void edit(int p){
            vector<int> grades,fix={p};
            for(int x:special){u(x).qual&=~1U; grades.push_back(x);}
            const int d=side(p);auto& q=ps[d];
            // Save the old left winner before every changed ancestor is recomputed.
            for(int z=(P+coord(p))>>1;z;z>>=1)
                if(q[z*2]>=0)fix.push_back(q[z*2]);
            int depth=H-1;
            for(int z=P+coord(p);z>1;z>>=1,depth--){
                if(!(z&1)&&q[z+1]>=0)fix.push_back(q[z+1]);
                int y=z>>1,old=q[y];
                q[y]=mn(q[2*y],q[2*y+1]);
                if(depth>0&&depth<=H/2&&!(depth&(depth-1))&&old!=q[y]){
                    int k=1+__builtin_ctz(depth);
                    if(old>=0){u(old).qual&=~(1U<<k);grades.push_back(old);}
                    if(q[y]>=0){u(q[y]).qual|=1U<<k;grades.push_back(q[y]);}
                }
            }
            newSpecial();grades.insert(grades.end(),special.begin(),special.end());
            root=insertBottom(root,p);grades.push_back(p);
            for(int x:grades)moveTo(x,desired(x));
            // All D values refer only to strictly smaller scales.
            for(int x:fix){
                int y=predecessor(x);
                S off=y<0?DP::empty():T.query(min(x,y),max(x,y)+1,true,true);
                writeAction(root,x,DP::lift(T.data[x],side(x),off));
            }
        }
        S get(int l,int r,bool gl,bool gr) {
            assert(wl<=l&&l<m&&m<r&&r<=wr);
            if(gl&&gr){
                ++ndual;int k=lt(l,r-1)?r-1:l;
                return DP::apply(suffix(root,k,3),DP::empty());
            }
            int x=winner(0,l-wl+int(gl)),y=winner(1,wr-r+int(gr));
            assert(x>=0||y>=0);
            assert(!gl||x<0||u(x).lev==0);
            assert(!gr||y<0||u(y).lev==0);
            A left=x<0?DP::id():gl?u(x).own:DP::lift(T.data[x],0,T.query(l,x+1,false,true));
            A right=y<0?DP::id():gr?u(y).own:DP::lift(T.data[y],1,T.query(y,r,true,false));
            if(x<0)return DP::apply(DP::cat(right,suffix(root,y,2)),DP::empty());
            if(y<0)return DP::apply(DP::cat(left,suffix(root,x,1)),DP::empty());
            if(lt(y,x)){swap(x,y);swap(left,right);}
            A mid=between(root,x,y,1<<side(x));
            A tail=suffix(root,y,3);
            return DP::apply(DP::cat(DP::cat(left,mid),DP::cat(right,tail)),DP::empty());
        }
        int validateRaw(int v,int t,int lo,int hi){
            if(v<0)return 0;
            assert((lo<0||lt(lo,v))&&(hi<0||lt(v,hi)));
            auto& z=u(v);assert(z.lev>=t&&z.lev==desired(v));
            push(v);int l=z.l,r=z.r;
            int size=1+validateRaw(l,z.lev,lo,v)+validateRaw(r,z.lev,v,hi);
            assert(abs(ht(l,z.lev)-ht(r,z.lev))<=1);
            auto old=z;
            pull(v);assert(z.prod==old.prod&&z.cnt==old.cnt&&z.mx==old.mx&&z.h==old.h);
            return size;
        }
        void validate(){
            assert(validateRaw(root,0,-1,-1)==wr-wl);
            vector<int> v(wr-wl);iota(v.begin(),v.end(),wl);
            sort(v.begin(),v.end(),[&](int a,int b){return lt(a,b);});
            int best[2]={-1,-1};A expected[4]={DP::id(),DP::id(),DP::id(),DP::id()};
            for(int x:v){
                int d=side(x);
                bool visible=best[d]<coord(x);
                assert(visible==(u(x).pen==0));
                if(!visible)continue;
                best[d]=coord(x);
                int y=predecessor(x);
                S off=y<0?DP::empty():T.brute(min(x,y)+1,max(x,y));
                assert(u(x).own==DP::lift(T.data[x],d,off));
                for(int mask=1;mask<4;mask++)if(mask&(1<<d))
                    expected[mask]=DP::cat(expected[mask],u(x).own);
            }
            for(int mask=0;mask<4;mask++)assert(vis(root,mask)==expected[mask]);
        }
    };
    vector<vector<unique_ptr<Window>>> w;
    template<class F> void each(int p,F f){
        for(int i=MIN_SCALE;i<levels;i++){
            auto& v=w[i][p>>(i+1)];
            if(v)f(*v);
        }
    }
    Dynamic(const vector<Item>& src): data(src),n(src.size()) {
        if(n<=BASE)return;
        while((1<<levels)<n)levels++;
        w.resize(levels);
        for(int i=MIN_SCALE;i<levels;i++){
            int P=1<<i;w[i].resize((n+2*P-1)/(2*P));
            for(int j=0;(2*j+1)*P<n;j++)w[i][j]=make_unique<Window>(*this,i,(2*j+1)*P);
        }
        vector<int> ord(n);iota(ord.begin(),ord.end(),0);
        sort(ord.begin(),ord.end(),[&](int x,int y){return lessKey(x,y);});
        for(int x:ord)each(x,[&](Window& b){b.order.push_back(x);});
        for(auto& row:w)for(auto& v:row)if(v)v->build();
    }
    void edit(int p,Item z) {
        assert(0<=p&&p<n);
        each(p,[&](Window& b){b.detach(p);});
        data[p]=z;
        each(p,[&](Window& b){b.edit(p);});
    }
    S query(int l,int r,bool gl=false,bool gr=false){
        assert(0<=l&&l<=r&&r<=n);
        if(r-l<=int(gl)+int(gr))return DP::empty();
        if(r-l<=BASE)return brute(l+int(gl),r-int(gr));
        const int i=31-__builtin_clz(unsigned(l^(r-1)));
        int j=l>>(i+1);
        assert(i>=MIN_SCALE&&i<levels&&w[i][j]);
        return w[i][j]->get(l,r,gl,gr);
    }
    void validate(){for(auto& row:w)for(auto& v:row)if(v)v->validate();}
};
long long points=0,comparisons=0,validations=0;
template<class DP> void check(int n,int style,int steps,mt19937_64& g){
    vector<Item> a(n);
    for(int i=0;i<n;i++){
        i64 key=i;
        if(style==1)key=-i;
        if(style==2)key=0;
        if(style==3)key=(i&1)?-i:i;
        if(style==4)key=i<n/2?(n/2-i)*2:(i-n/2)*2+1;
        if(style==5)key=g()%37;
        a[i]={key,i64(g()%20001)-10000};
    }
    Dynamic<DP> s(a);
    auto chk=[&](int l,int r){
        auto z=s.query(l,r);
        auto ref=s.brute(l,r);comparisons++;
        if(!(z==ref))throw runtime_error("comparison failed n="+to_string(n)+" style="+to_string(style)+" l="+to_string(l)+" r="+to_string(r));
    };
    for(int t=0;t<=steps;t++){
        if(t){
            int p=(t%7==0)?n/2:g()%n;
            i64 key=t%7==0?(t%14?-1000000:1000000):((t%3)?i64(g()%25)-12:a[p].key);
            a[p]={key,i64(g()%200001)-100000};s.edit(p,a[p]);points++;
        }
        chk(0,n);
        for(int q=0;q<25;q++){int l=g()%n,r=g()%n;if(l>r)swap(l,r);chk(l,r+1);}
        if(t==steps||t%41==0){
            s.validate();validations++;
            if(n<=80)for(int l=0;l<n;l++)for(int r=l+1;r<=n;r++)chk(l,r);
        }
    }
}
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc>1&&string(argv[1])=="--exhaust"){
#ifndef EVERY_SEAM
        cerr<<"Rebuild with -DEVERY_SEAM (no brute force except singleton intervals).\n";
        return 2;
#else
        constexpr int n=7;
        mt19937_64 g(912871);
        for(auto& t:Automaton::table)for(auto& p:t)for(auto& q:p)q=g()%Automaton::K;
        vector<int> p(n);iota(p.begin(),p.end(),0);
        int perms=0;
        do {
            ++perms;
            vector<Item> a(n);
            for(int i=0;i<n;i++)a[i]={2*p[i],i+2};
            Dynamic<Automaton> ds(a);
            for(int x=0;x<n;x++){
                for(int k=0;k<=n;k++){
                    ds.edit(x,{2*k-1,k+3});++points;
                    for(int l=0;l<n;l++)for(int r=l+1;r<=n;r++){
                        if(ds.query(l,r)!=ds.brute(l,r))throw runtime_error("exhaust query mismatch");
                        ++comparisons;
                    }
                    ds.edit(x,a[x]);++points;
                }
            }
            ds.validate();++validations;
        }while(next_permutation(p.begin(),p.end()));
        cout<<"PASS exhaustive permutations="<<perms<<" edits_with_restore="<<points
            <<" interval_comparisons="<<comparisons<<" validations="<<validations<<"\n";
        return 0;
#endif
    }
    if(argc>1&&string(argv[1])=="--test"){
        mt19937_64 g(169123);
        for(auto& t:Automaton::table)for(auto& p:t)for(auto& q:p)q=g()%Automaton::K;
        int steps=argc>2?stoi(argv[2]):55;
        for(int n:{1,12,13,18,19,25,37,56,80,128,239,513})for(int st=0;st<6;st++){
            check<Automaton>(n,st,steps,g);
            check<WeightMIS>(n,st,steps,g);
        }
        cout<<"PASS edits="<<points<<" interval_comparisons="<<comparisons<<" validations="<<validations
            <<" open="<<nopen<<" close="<<nclose<<" paint="<<npaint<<" pure_nodes="<<npure
            <<" dual_large="<<ndual<<" tier_moves="<<nmove<<"\n";
        return 0;
    }
    int n,q;if(!(cin>>n>>q))return 0;
    vector<Item> a(n);for(auto& p:a)cin>>p.key>>p.val;
    Dynamic<WeightMIS> s(a);
    for(int i=0;i<q;i++){
        int op,x;cin>>op>>x;--x;
        if(op==1){Item z;cin>>z.key>>z.val;s.edit(x,z);}
        else {int r;cin>>r;cout<<s.query(x,r).m<<'\n'<<flush;}
    }
}

