#ifndef DYNAMIC_PATH_FIXED_K_LINEAR_HPP
#define DYNAMIC_PATH_FIXED_K_LINEAR_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

// Edge weights and all intermediate sums/potentials must have absolute value
// < INF/4. This reference uses signed 64-bit integer arithmetic.
// The proof also works with exact real arithmetic.
struct DynamicPathMatchingLinear {
    using W = std::int64_t;
    static constexpr W INF = (W(1) << 61);
    enum Mode { Exact, AtMost, AtLeast };

    struct Min {
        W v = INF;
        int l = 0, r = 0;
        bool valid() const { return v != INF; }
    };
    struct Node {
        Min v[2], p[2]; // parity min, ordered opposite-parity pair min
    };
    struct Seg {
        int n = 0;
        std::vector<Node> tr;
        std::vector<W> lazy;
        static Min mn(Min a, Min b) { return a.v <= b.v ? a : b; }
        static Node join(const Node& a, const Node& b) {
            Node c;
            for (int p = 0; p < 2; ++p) {
                c.v[p] = mn(a.v[p], b.v[p]);
                c.p[p] = mn(a.p[p], b.p[p]);
                if (a.v[p].valid() && b.v[p^1].valid())
                    c.p[p] = mn(c.p[p], {a.v[p].v + b.v[p^1].v,
                                         a.v[p].l, b.v[p^1].l});
            }
            return c;
        }
        Seg() = default;
        explicit Seg(const std::vector<W>& q) : n(int(q.size())-1),
            tr(4*n+4), lazy(4*n+4, 0) {
            build(1, 1, n, q);
        }
        void build(int o, int l, int r, const std::vector<W>& q) {
            if (l == r) { tr[o].v[l&1] = {q[l], l, l}; return; }
            int m = (l+r)/2;
            build(o*2, l, m, q); build(o*2+1, m+1, r, q);
            tr[o] = join(tr[o*2], tr[o*2+1]);
        }
        void apply(int o, W t) {
            for (int p=0; p<2; ++p)
                if (tr[o].v[p].valid()) tr[o].v[p].v += p ? -t : t;
            // Ordered pair sums of opposite parities never change.
            lazy[o] += t;
        }
        void push(int o) {
            if (lazy[o]) {
                apply(o*2, lazy[o]); apply(o*2+1, lazy[o]); lazy[o]=0;
            }
        }
        void add(int o, int l, int r, int L, int R, W t) {
            if (L<=l && r<=R) { apply(o,t); return; }
            push(o); int m=(l+r)/2;
            if (L<=m) add(o*2,l,m,L,R,t);
            if (R>m) add(o*2+1,m+1,r,L,R,t);
            tr[o]=join(tr[o*2],tr[o*2+1]);
        }
        void add(int l, int r, W t) {
            if (l<=r && t) add(1,1,n,l,r,t);
        }
        Node query(int o, int l, int r, int L, int R) {
            if (L<=l && r<=R) return tr[o];
            push(o); int m=(l+r)/2;
            if (R<=m) return query(o*2,l,m,L,R);
            if (L>m) return query(o*2+1,m+1,r,L,R);
            return join(query(o*2,l,m,L,R), query(o*2+1,m+1,r,L,R));
        }
        Node query(int l,int r) {
            if(l>r) return {};
            return query(1,1,n,l,r);
        }
        W point(int x) { return query(x,x).v[x&1].v; }
    };

    struct Move {
        W g = -INF;
        int l=0, r=0, d=0;
        bool valid() const { return l!=0; }
    };
    using Key = std::tuple<W,int,int>;

    // Indexed binary max-heap keyed by gap's left boundary.
    struct Heap {
        std::vector<Move> h;
        std::vector<int> id,pos;
        Heap()=default;
        explicit Heap(int n):pos(n+1,-1){h.reserve(n+1);id.reserve(n+1);}
        static bool less(const Move&a,const Move&b){
            return std::tie(a.g,a.l,a.r)<std::tie(b.g,b.l,b.r);
        }
        void sw(int a,int b){
            std::swap(h[a],h[b]);std::swap(id[a],id[b]);
            pos[id[a]]=a;pos[id[b]]=b;
        }
        void up(int i){while(i && less(h[(i-1)/2],h[i])){sw(i,(i-1)/2);i=(i-1)/2;}}
        void down(int i){
            while(2*i+1<(int)h.size()){
                int j=2*i+1;
                if(j+1<(int)h.size() && less(h[j],h[j+1]))++j;
                if(!less(h[i],h[j]))break;
                sw(i,j);i=j;
            }
        }
        void append(int L,Move m){pos[L]=(int)h.size();h.push_back(m);id.push_back(L);}
        void finish(){for(int i=(int)h.size()/2-1;i>=0;--i)down(i);}
        void insert(int L,Move m){assert(pos[L]==-1);append(L,m);up((int)h.size()-1);}
        void erase(int L){
            int i=pos[L];assert(i>=0);
            sw(i,(int)h.size()-1);pos[L]=-1;h.pop_back();id.pop_back();
            if(i<(int)h.size()){
                if(i && less(h[(i-1)/2],h[i]))up(i);
                else down(i);
            }
        }
        Move best()const{return h.empty()?Move{}:h[0];}
    };
    struct Gap { Move a, d; };
    struct Event {W g; int t,l,r;};
    static bool before(const Event&a,const Event&b){
        return a.g!=b.g?a.g>b.g:a.t<b.t;
    }
    // In-place deterministic median-of-medians selection.
    static void selectEvent(std::vector<Event>& a,int l,int r,int k){
        while(r-l>24){
            int m=0;
            for(int i=l;i<r;i+=5){
                int j=std::min(i+5,r);
                std::sort(a.begin()+i,a.begin()+j,before);
                std::swap(a[l+m++],a[i+(j-i)/2]);
            }
            selectEvent(a,l,l+m,l+m/2);
            Event p=a[l+m/2];
            int x=l,y=l,z=r;
            while(y<z){
                if(before(a[y],p))std::swap(a[x++],a[y++]);
                else if(before(p,a[y]))std::swap(a[y],a[--z]);
                else ++y;
            }
            if(k<x)r=x;
            else if(k>=z)l=z;
            else return;
        }
        std::sort(a.begin()+l,a.begin()+r,before);
    }
    // Local-maximum pair deletions: O(n) unsorted exact marginal values.
    static std::vector<Event> events(const std::vector<W>&q){
        int n=(int)q.size()-1;
        std::vector<int> prv(n+2),nxt(n+2),que;
        std::vector<unsigned char> alive(n+2,1);
        que.reserve(4*n);
        for(int i=0;i<=n+1;++i){prv[i]=i-1;nxt[i]=i+1;}
        for(int i=1;i<n;++i)que.push_back(i);
        std::vector<Event> out;out.reserve(n/2);
        for(std::size_t z=0;z<que.size();++z){
            int l=que[z];
            if(l<=0 || l>n || !alive[l])continue;
            int r=nxt[l];if(r>n)continue;
            int L=prv[l],R=nxt[r];W p=q[l]+q[r];
            if((L>0 && q[L]+q[l]>p) || (R<=n && q[r]+q[R]>p))continue;
            out.push_back({p,(int)out.size(),l,r});
            alive[l]=alive[r]=0;nxt[L]=R;prv[R]=L;
            if(L>0){que.push_back(L);if(prv[L]>0)que.push_back(prv[L]);}
            if(R<=n)que.push_back(R);
        }
        assert((int)out.size()==n/2);
        return out;
    }

    int n, k, cnt=0;
    Mode mode;
    W total=0, lambda=0;
    std::vector<W> w; // edge i=(i,i+1), 1-based
    Seg seg;
    std::set<int> freev; // includes 0,n+1 sentinels
    std::vector<Gap> gaps; // keyed by left gap boundary
    Heap aug, dec;

    static Key key(const Move& m) { return {m.g,m.l,m.r}; }
    void drop(int L) {
        if(gaps[L].a.valid()) aug.erase(L);
        if(gaps[L].d.valid()) dec.erase(L);
        gaps[L]={};
    }
    void make(int L,int R) {
        assert(!gaps[L].a.valid() && !gaps[L].d.valid());
        if ((R-L)%2==0) return; // transient invalid gap during an atomic flip
        if (L>0 && R<=n) {
            gaps[L].a={seg.point(L)+seg.point(R),L,R,1};
            aug.insert(L,gaps[L].a);
        }
        Min p=seg.query(L+1,R-1).p[(L+1)&1];
        if(p.valid()) {
            gaps[L].d={-p.v,p.l,p.r,-1};
            dec.insert(L,gaps[L].d);
        }
    }
    void toggle(int v) {
        auto it=freev.lower_bound(v);
        if(*it==v) {
            int L=*std::prev(it),R=*std::next(it);
            drop(L); drop(v); freev.erase(it); make(L,R);
        } else {
            int L=*std::prev(it), R=*it;
            drop(L); freev.insert(v); make(L,v); make(v,R);
        }
    }
    void flip(const Move& m) {
        assert(m.valid());
        toggle(m.l); toggle(m.r);
        cnt+=m.d; total+=m.g;
    }
    Move bestStep(int d) const {
        return (d==1?aug:dec).best();
    }
    std::pair<int,int> gapOf(int e) const {
        auto it=freev.upper_bound(e);
        return {*std::prev(it),*it};
    }
    bool selected(int e) const {
        auto [L,R]=gapOf(e);
        return e>L && e+1<R && ((e-L)&1);
    }
    Move constrained(int e) {
        auto [L,R]=gapOf(e);
        Node a=seg.query(L+1,e), b=seg.query(e+1,R-1);
        Min x=a.v[(L+1)&1], y=b.v[L&1];
        Move z;
        auto take=[&](Move m) {
            if(!z.valid() || (__int128)m.g-(__int128)lambda*m.d >
                             (__int128)z.g-(__int128)lambda*z.d) z=m;
        };
        W qL=0,qR=0;
        if(L>0) qL=seg.point(L);
        if(R<=n) qR=seg.point(R);
        if(L>0 && R<=n) take({qL+qR,L,R,1});
        if(x.valid() && y.valid()) take({-x.v-y.v,x.l,y.l,-1});
        if(L>0 && y.valid()) take({qL-y.v,L,y.l,0});
        if(R<=n && x.valid()) take({qR-x.v,x.l,R,0});
        return z;
    }
    explicit DynamicPathMatchingLinear(const std::vector<W>& weights,int K,Mode M=Exact)
        : n(int(weights.size())+1), k(K), mode(M), w(n), gaps(n+1) {
        assert(0<=k && k<=n/2);
        std::vector<W> q(n+1,0);
        for(int i=1;i<n;++i) {w[i]=weights[i-1];q[i+1]=w[i]-q[i];}
        seg=Seg(q);aug=Heap(n);dec=Heap(n);
        auto ev=events(q);
        int positive=0;
        for(const auto&e:ev)positive+=e.g>0;
        cnt=mode==Exact?k:(mode==AtMost?std::min(k,positive):std::max(k,positive));
        std::vector<unsigned char> matched(n+1,0);
        if(cnt){
            selectEvent(ev,0,(int)ev.size(),cnt-1);
            for(int j=0;j<cnt;++j){
                matched[ev[j].l]=matched[ev[j].r]=1;
                total+=ev[j].g;
            }
            if(mode==Exact || (mode==AtMost && cnt<positive) ||
                               (mode==AtLeast && cnt>positive))
                lambda=ev[cnt-1].g;
        } else if(mode==Exact || (mode==AtMost && positive>0)){
            for(int i=1;i<n;++i)lambda=std::max(lambda,w[i]);
        }
        // Sorted hints give linear ordered-set initialization.
        freev.insert(freev.end(),0);
        for(int i=1;i<=n;++i)if(!matched[i])freev.insert(freev.end(),i);
        freev.insert(freev.end(),n+1);
        // Each matched gap scanned once; total linear.
        for(auto i=freev.begin(),j=std::next(i);j!=freev.end();++i,++j){
            int L=*i,R=*j;
            assert((R-L)&1);
            if(L>0 && R<=n){
                gaps[L].a={q[L]+q[R],L,R,1};aug.append(L,gaps[L].a);
            }
            Min pref,p;
            for(int x=L+1;x<R;++x){
                if((x&1)==((L+1)&1))pref=Seg::mn(pref,{q[x],x,x});
                else if(pref.valid())p=Seg::mn(p,{pref.v+q[x],pref.l,x});
            }
            if(p.valid()){
                gaps[L].d={-p.v,p.l,p.r,-1};dec.append(L,gaps[L].d);
            }
        }
        aug.finish();dec.finish();
    }

    void setWeight(int e,W val) { // e 1-based
        assert(1<=e && e<n);
        W delta=val-w[e]; if(!delta)return;
        if(selected(e))total+=delta;
        auto [L,R]=gapOf(e);
        drop(L);
        seg.add(e+1,n,((e+1)&1)?-delta:delta);
        w[e]=val;make(L,R);
        // At the old supporting penalty, a single constrained repair suffices.
        Move m=constrained(e);
        if(m.valid() && (__int128)m.g-(__int128)lambda*m.d>0)flip(m);
        if(mode==Exact) {
            if(cnt!=k){
                Move z=bestStep(cnt<k?1:-1); assert(z.valid());
                flip(z);lambda=z.d*z.g;
            }
        } else if(mode==AtMost) {
            if(cnt>k){
                Move z=bestStep(-1);assert(z.valid());flip(z);lambda=-z.g;
            } else if(lambda>0 && cnt<k) {
                Move z=bestStep(1);
                if(z.valid() && z.g>0){flip(z);lambda=z.g;}
                else lambda=0;
            }
        } else {
            if(cnt<k){
                Move z=bestStep(1);assert(z.valid());flip(z);lambda=z.g;
            } else if(lambda<0 && cnt>k){
                Move z=bestStep(-1);
                if(z.valid() && z.g>0){flip(z);lambda=-z.g;}
                else lambda=0;
            }
        }
        assert(mode!=Exact || cnt==k);
        assert(mode!=AtMost || cnt<=k);
        assert(mode!=AtLeast || cnt>=k);
    }
    void setExactTarget(int K) {
        assert(mode==Exact && 0<=K && K<=n/2);
        k=K;
        while(cnt!=k){
            Move z=bestStep(cnt<k?1:-1);assert(z.valid());
            flip(z);lambda=z.d*z.g;
        }
    }
    W value() const {return total;}
    int cardinality() const {return cnt;}
    std::vector<int> unmatched() const {
        return {std::next(freev.begin()),std::prev(freev.end())};
    }
    std::vector<int> matchingEdges() const {
        std::vector<int> out;
        for(auto i=freev.begin(),j=std::next(i);j!=freev.end();++i,++j)
            for(int e=*i+1;e+1<*j;e+=2)out.push_back(e);
        return out;
    }
};

// Array interface: a is 0-based, updates and returned interval endpoints
// are 1-based inclusive. At most K is implemented as matching >=n-K.
struct DynamicDisjointSubarraysLinear {
    using W=DynamicPathMatchingLinear::W;
    int n;
    std::vector<W> a;
    W sum=0;
    DynamicPathMatchingLinear ds;
    static std::vector<W> edges(const std::vector<W>& a){
        std::vector<W> w;
        w.reserve(a.size()*2-1);
        for(int i=0;i<(int)a.size();++i){if(i)w.push_back(0);w.push_back(-a[i]);}
        return w;
    }
    DynamicDisjointSubarraysLinear(const std::vector<W>& a_,int k,bool atMost=false)
        :n((int)a_.size()),a(a_),ds(edges(a_),n-k,atMost?DynamicPathMatchingLinear::AtLeast:DynamicPathMatchingLinear::Exact){
        assert(n>0 && 0<=k && k<=n);
        for(W x:a)sum+=x;
    }
    void set(int i,W x){assert(1<=i&&i<=n);sum+=x-a[i-1];a[i-1]=x;ds.setWeight(2*i-1,-x);}
    void setExactTarget(int k){assert(0<=k&&k<=n);ds.setExactTarget(n-k);}
    W value()const{return sum+ds.value();}
    std::vector<std::pair<int,int>> intervals()const{
        std::vector<int> u=ds.unmatched();
        std::vector<std::pair<int,int>> ans;
        for(int i=0;i<(int)u.size();i+=2){
            assert((u[i]&1) && !(u[i+1]&1));
            ans.emplace_back((u[i]+1)/2,u[i+1]/2);
        }
        return ans;
    }
};
#endif
