// Amortized reference backend for unweighted Cartesian-tree MIS.
// Equal priorities are broken by current sequence order.
// See AMORTIZED-BACKEND.md and PROOF.md for the model and bounds.

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <unordered_set>
#include <vector>
using namespace std;
using Coord=__uint128_t;
constexpr Coord LIMIT=Coord(1)<<126;
struct Seq;
struct Point {long long priority=0; Coord pos=0; Seq* leaf=nullptr; int group=0,buildSide[2]{};};
bool lessKey(Point*x,Point*y){return x!=y&&x&&(!y||x->priority<y->priority||(x->priority==y->priority&&x->pos<y->pos));}
Point* minKey(Point*x,Point*y){return lessKey(x,y)?x:y;}
bool further(Point*x,Point*y,int d){return x&&(!y||(d==0?x->pos>y->pos:x->pos<y->pos));}
struct PosProbe {Coord pos;int d;};
struct KeyCmp {
    using is_transparent=void;
    bool operator()(Point*x,Point*y)const{return lessKey(x,y);}
    bool operator()(Point*x,PosProbe y)const{return y.d==0?x->pos<y.pos:x->pos>y.pos;}
    bool operator()(PosProbe x,Point*y)const{return x.d==0?x.pos<y->pos:x.pos>y->pos;}
};
// Suffix/prefix records from one cohort are simultaneously sorted by key and
// by oriented position. Tiny sets use contiguous storage; large sets keep the
// deterministic ordered-tree bound during long reveal/delete sequences.
struct Record {
    using Tree=set<Point*,KeyCmp>;
    vector<Point*> values;unique_ptr<Tree> tree;
    static constexpr int threshold=32;
    struct Iterator {
        using iterator_category=forward_iterator_tag;
        using value_type=Point*;using difference_type=ptrdiff_t;
        using pointer=Point*const*;using reference=Point*const&;
        const Record* owner=nullptr;size_t index=0;Tree::const_iterator key{};
        reference operator*()const{return owner->tree?*key:owner->values[index];}
        Iterator& operator++(){if(owner->tree)++key;else ++index;return *this;}
        Iterator operator++(int){Iterator previous=*this;++*this;return previous;}
        bool operator==(const Iterator&o)const{
            if(owner!=o.owner)return false;
            return !owner||(owner->tree?key==o.key:index==o.index);
        }
        bool operator!=(const Iterator&o)const{return !(*this==o);}
    };
    Iterator begin()const{return {this,0,tree?tree->begin():Tree::const_iterator{}};}
    Iterator end()const{return {this,values.size(),tree?tree->end():Tree::const_iterator{}};}
    size_t size()const{return tree?tree->size():values.size();}
    bool empty()const{return !size();}
    Iterator lower_bound(Point*p)const{
        if(tree)return {this,0,tree->lower_bound(p)};
        auto i=std::lower_bound(values.begin(),values.end(),p,KeyCmp{});return {this,size_t(i-values.begin()),{}};
    }
    Iterator upper_bound(PosProbe p)const{
        if(tree)return {this,0,tree->upper_bound(p)};
        auto i=std::upper_bound(values.begin(),values.end(),p,KeyCmp{});return {this,size_t(i-values.begin()),{}};
    }
    size_t count(Point*p)const{auto i=lower_bound(p);return i!=end()&&*i==p;}
    void grow(){
        if(int(values.size())<=threshold)return;
        tree=make_unique<Tree>();for(Point*p:values)tree->insert(tree->end(),p);
        vector<Point*>().swap(values);
    }
    void insert(Point*p){
        if(tree){tree->insert(p);return;}
        auto it=std::lower_bound(values.begin(),values.end(),p,KeyCmp{});
        if(it==values.end()||*it!=p){values.insert(it,p);grow();}
    }
    void insert(Iterator,Point*p){
        // This overload is used for points copied in strictly increasing order.
        if(tree){tree->insert(tree->end(),p);return;}
        assert(values.empty()||lessKey(values.back(),p));values.push_back(p);grow();
    }
    void erase(Point*p){
        if(tree){tree->erase(p);if(int(tree->size())<=threshold/2){values.assign(tree->begin(),tree->end());tree.reset();}return;}
        auto it=std::lower_bound(values.begin(),values.end(),p,KeyCmp{});
        assert(it!=values.end()&&*it==p);values.erase(it);
    }
    size_t bytes()const{return values.capacity()*sizeof(Point*)+
        (tree?sizeof(Tree)+tree->size()*sizeof(std::_Rb_tree_node<Point*>):0);}
};
struct Group {int id; Record rec[2]; explicit Group(int id):id(id){}};
struct F {int a=0,b=1;};
int applyF(F f,int s){return (s&~1)+((s&1)?f.b:f.a);}
F compose(F f,F g){return {applyF(f,g.a),applyF(f,g.b)};}
F unary(int side){int z=side&~1;return {z+((side&1)?0:3),z};}
int combineDP(int x,int y){return (x&~1)+(y&~1)+(((x|y)&1)?0:3);}

struct Item {Point*p;int d,side;};
// A prefix of unary MIS transitions can be discarded in O(1) once its
// indices are known. A side with g=1 resets the incoming bit; preceding
// zero-side bits alternate. suffix[] stores the canonical run on input 0.
struct PackedPath {
    vector<Item> items;vector<int> suffix,lastReset;
    void finish(){
        int n=int(items.size());suffix.resize(n+1);lastReset.resize(n+1);
        suffix[n]=0;lastReset[0]=-1;
        for(int i=0;i<n;++i)lastReset[i+1]=(items[i].side&1)?i:lastReset[i];
        for(int i=n-1;i>=0;--i)suffix[i]=applyF(unary(items[i].side),suffix[i+1]);
    }
    int keyIndex(Point*p,bool strict)const{
        int l=0,r=int(items.size());while(l<r){int m=(l+r)/2;
            if(strict?!lessKey(p,items[m].p):lessKey(items[m].p,p))l=m+1;else r=m;}
        return l;
    }
    int past(Point*p,int d)const{
        if(!p)return 0;
        int l=0,r=int(items.size());while(l<r){int m=(l+r)/2;
            if(further(items[m].p,p,d))r=m;else l=m+1;}return l;
    }
    F range(int l,int r)const{
        if(l>=r)return {};
        int g=suffix[r]&1,b=suffix[l]&1,inc=(suffix[l]&~1)-(suffix[r]&~1);
        int z=lastReset[r],run=r-max(l,z+1);
        int alt=inc+((run&1)?(g?2:-2):0)+(b^(z<l));
        return g?F{alt,inc+b}:F{inc+b,alt};
    }
    F part(int from,Point*guard,Point*lo,Point*hi)const{
        int l=from,r=int(items.size());
        if(guard)l=max(l,keyIndex(guard,false));
        if(lo)l=max(l,keyIndex(lo,true));
        if(hi)r=keyIndex(hi,false);
        return range(l,r);
    }
};

// Immutable leaf-oriented AVL ropes. Copying a handle shares a subtree.
struct Rope;
using R=shared_ptr<const Rope>;
struct Rope {
    R l,r;shared_ptr<const PackedPath> packed;Point *first,*last;int height,beg=0,end=0;F agg;
    Rope(shared_ptr<const PackedPath> p,int a,int b):packed(move(p)),first(packed->items[a].p),
        last(packed->items[b-1].p),height(1),beg(a),end(b),agg(packed->range(a,b)){}
    Rope(R a,R b):l(move(a)),r(move(b)),first(l->first),last(r->last),
        height(1+max(l->height,r->height)),agg(compose(l->agg,r->agg)){}
};
R branch(R a,R b){if(!a)return b;if(!b)return a;return make_shared<Rope>(move(a),move(b));}
R balance(R a,R b){
    if(a->height>b->height+1){
        if(a->l->height>=a->r->height)return branch(a->l,branch(a->r,b));
        R m=a->r;return branch(branch(a->l,m->l),branch(m->r,b));
    }
    if(b->height>a->height+1){
        if(b->r->height>=b->l->height)return branch(branch(a,b->l),b->r);
        R m=b->l;return branch(branch(a,m->l),branch(m->r,b->r));
    }
    return branch(a,b);
}
R join(R a,R b){
    if(!a)return b;
    if(!b)return a;
    if(a->height>b->height+1)return balance(a->l,join(a->r,b));
    if(b->height>a->height+1)return balance(join(a,b->l),b->r);
    return branch(a,b);
}
// [lo,hi), a null lower bound means minus infinity; a null upper bound plus infinity.
R slice(const R&t,Point*lo,Point*hi){
    if(!t||(lo&&lessKey(t->last,lo))||(hi&&!lessKey(t->first,hi)))return {};
    if((!lo||!lessKey(t->first,lo))&&(!hi||lessKey(t->last,hi)))return t;
    if(!t->l){int a=t->beg,b=t->end;
        if(lo)a=max(a,t->packed->keyIndex(lo,false));
        if(hi)b=min(b,t->packed->keyIndex(hi,false));
        return a<b?make_shared<Rope>(t->packed,a,b):R{};}
    return join(slice(t->l,lo,hi),slice(t->r,lo,hi));
}
F strictFold(const R&t,Point*lo,Point*hi){
    if(!t||(lo&&!lessKey(lo,t->last))||(hi&&!lessKey(t->first,hi)))return {};
    if((!lo||lessKey(lo,t->first))&&(!hi||lessKey(t->last,hi)))return t->agg;
    if(!t->l){int a=t->beg,b=t->end;
        if(lo)a=max(a,t->packed->keyIndex(lo,true));
        if(hi)b=min(b,t->packed->keyIndex(hi,false));
        return t->packed->range(a,b);}
    return compose(strictFold(t->l,lo,hi),strictFold(t->r,lo,hi));
}
Point* firstBeat(const R&t,Point*lim,int d){
    if(!t||!further(t->last,lim,d))return nullptr;
    auto u=t.get();
    while(u->l)u=further(u->l->last,lim,d)?u->l.get():u->r.get();
    int k=max(u->beg,u->packed->past(lim,d));assert(k<u->end);return u->packed->items[k].p;
}
struct Cut {
    static inline int bucket=32;
    struct V {
        V*l=nullptr,*r=nullptr;Point* last=nullptr;int height=1;R paths[3];vector<Item> rows;
        V()=default;
        V(V*a,V*b):l(a),r(b){}
    };
    static void repack(V*u){
        u->last=u->rows.back().p;shared_ptr<PackedPath> p[3];for(auto &x:p)x=make_shared<PackedPath>();
        Point*m[2]{};
        for(auto item:u->rows){int d=item.d;if(further(item.p,m[d],d)){m[d]=item.p;p[d]->items.push_back(item);p[2]->items.push_back(item);}}
        for(int d=0;d<2;++d){p[d]->finish();int n=int(p[d]->items.size());u->paths[d]=n?make_shared<Rope>(p[d],0,n):R{};}
        if(!m[0]||!m[1])u->paths[2]=u->paths[m[0]?0:1];
        else{p[2]->finish();u->paths[2]=make_shared<Rope>(p[2],0,int(p[2]->items.size()));}
    }
    V*root=nullptr;
    static inline long long pulls=0,changes=0,hiddenBucket=0,hiddenHigher=0;
    static void destroy(V*u){if(u){destroy(u->l);destroy(u->r);delete u;}}
    ~Cut(){destroy(root);}
    static void pull(V*u){
        ++pulls;auto a=u->l,b=u->r;
        u->last=b->last;u->height=1+max(a->height,b->height);
        Point*q[2];R tails[2];
        for(int d=0;d<2;++d){
            q[d]=firstBeat(b->paths[d],a->paths[d]?a->paths[d]->last:nullptr,d);
            tails[d]=q[d]?slice(b->paths[d],q[d],nullptr):R{};
            u->paths[d]=join(a->paths[d],tails[d]);
        }
        if(!q[0]||!q[1]){u->paths[2]=join(a->paths[2],q[0]?tails[0]:tails[1]);return;}
        int x=lessKey(q[0],q[1])?0:1;
        u->paths[2]=join(a->paths[2],join(slice(tails[x],nullptr,q[1-x]),slice(b->paths[2],q[1-x],nullptr)));
    }
    static V* turn(V*u,int d){
        V*v=d?u->r:u->l;
        if(d){u->r=v->l;v->l=u;}else{u->l=v->r;v->r=u;}
        pull(u);pull(v);return v;
    }
    static V* fix(V*u){
        pull(u);int bal=u->r->height-u->l->height;
        if(bal>1){if(u->r->l->height>u->r->r->height)u->r=turn(u->r,0);return turn(u,1);}
        if(bal< -1){if(u->l->r->height>u->l->l->height)u->l=turn(u->l,1);return turn(u,0);}
        return u;
    }
    static V* put(V*u,Point*p,int d,int side,bool&changed,bool&weightOnly){
        if(!u){assert(side>=0);u=new V;u->rows.push_back({p,d,side});repack(u);changed=true;return u;}
        if(!u->l){
            auto &v=u->rows;auto it=lower_bound(v.begin(),v.end(),p,[](auto a,Point*x){return lessKey(a.p,x);});
            if(it!=v.end()&&it->p==p){
                if(side==it->side)return u;
                changed=true;if(side<0)v.erase(it);else{
                    weightOnly=true;it->side=side;
                    auto path=u->paths[d];int j=path?path->packed->keyIndex(p,false):0;
                    if(!path||j==int(path->packed->items.size())||path->packed->items[j].p!=p){
                        ++hiddenBucket;changed=false;return u;}
                }
            }else{assert(side>=0);changed=true;v.insert(it,{p,d,side});}
            if(v.empty()){delete u;return nullptr;}
            if(int(v.size())<=2*bucket){repack(u);return u;}
            V*w=new V;w->rows.assign(v.begin()+bucket,v.end());v.resize(bucket);repack(u);repack(w);
            V*up=new V(u,w);pull(up);return up;
        }
        bool right=lessKey(u->l->last,p);V*& part=right?u->r:u->l;
        part=put(part,p,d,side,changed,weightOnly);
        if(!changed)return u;
        if(weightOnly&&right&&u->l->paths[d]&&!further(p,u->l->paths[d]->last,d)){
            ++hiddenHigher;changed=false;return u;}
        if(!u->l||!u->r){V*v=u->l?u->l:u->r;delete u;return v;}
        return fix(u);
    }
    void setValue(Point*p,int d,int side){bool changed=false,weightOnly=false;root=put(root,p,d,side,changed,weightOnly);changes+=changed;}
    int get(Point*p)const{
        V*u=root;while(u->l)u=lessKey(u->l->last,p)?u->r:u->l;
        auto it=lower_bound(u->rows.begin(),u->rows.end(),p,[](auto a,Point*x){return lessKey(a.p,x);});
        assert(it!=u->rows.end()&&it->p==p);return it->side;
    }
    static V* build(const vector<Item>&v,int l,int r){
        if(l==r)return nullptr;
        if(r-l<=2*bucket){V*u=new V;u->rows.assign(v.begin()+l,v.begin()+r);repack(u);return u;}
        int m=(l+r)/2;auto u=new V(build(v,l,m),build(v,m,r));pull(u);return u;
    }
};

struct Piece {
    vector<Item> rows;PackedPath paths[3];
    void rebuild(){
        Point*m[2]{};for(auto &p:paths)p.items.clear();
        for(auto row:rows){int d=row.d;if(further(row.p,m[d],d)){
            m[d]=row.p;paths[d].items.push_back(row);paths[2].items.push_back(row);}}
        for(auto &p:paths)p.finish();
    }
    F fold(int kind,Point*lo,Point*hi,Point**lim)const{
        bool skip=lo&&!lessKey(lo,rows.back().p);F ans;
        if(!skip){
            if(kind<2){auto &p=paths[kind];ans=p.part(p.past(lim[kind],kind),nullptr,lo,hi);}
            else{
                int a[2];Point*q[2];
                for(int d=0;d<2;++d){auto &p=paths[d];a[d]=p.past(lim[d],d);
                    q[d]=a[d]==int(p.items.size())?nullptr:p.items[a[d]].p;}
                if(q[0]||q[1]){
                    int i=lessKey(q[0],q[1])?0:1;
                    ans=paths[i].part(a[i],nullptr,lo,minKey(q[1-i],hi));
                    if(q[1-i])ans=compose(ans,paths[2].part(0,q[1-i],lo,hi));
                }
            }
        }
        for(int d=0;d<2;++d){auto &v=paths[d].items;if(!v.empty()&&further(v.back().p,lim[d],d))lim[d]=v.back().p;}
        return ans;
    }
};
struct BlockCut {
    vector<Piece> pieces;int count=0,scaleAt=0,B=32;
    static inline double factor=1;mutable bool dirty=true;mutable F all;
    void build(const vector<Item>&v,bool split){
        dirty=true;count=scaleAt=int(v.size());B=split?max(8,int(sqrt(max(1,count))*factor+.5)):1000000000;
        pieces.clear();
        for(int l=0;l<count;l+=B){pieces.emplace_back();auto &b=pieces.back();
            b.rows.assign(v.begin()+l,v.begin()+min(count,l+B));b.rebuild();}
    }
    int piece(Point*p)const{
        int l=0,r=int(pieces.size())-1;while(l<r){int m=(l+r)/2;
            if(lessKey(pieces[m].rows.back().p,p))l=m+1;else r=m;}
        return l;
    }
    static auto locate(vector<Item>&v,Point*p){return lower_bound(v.begin(),v.end(),p,[](auto a,Point*x){return lessKey(a.p,x);});}
    int get(Point*p)const{
        auto &v=pieces[piece(p)].rows;auto it=lower_bound(v.begin(),v.end(),p,[](auto a,Point*x){return lessKey(a.p,x);});
        assert(it!=v.end()&&it->p==p);return it->side;
    }
    vector<Item> flat()const{vector<Item>v;v.reserve(count);for(auto &b:pieces)v.insert(v.end(),b.rows.begin(),b.rows.end());return v;}
    void set(Point*p,int d,int s,bool split){
        if(!count){assert(s>=0);build({{p,d,s}},split);return;}
        int i=piece(p);auto &v=pieces[i].rows;auto it=locate(v,p);
        if(it!=v.end()&&it->p==p){if(it->side==s)return;if(s<0){v.erase(it);--count;}else it->side=s;}
        else{assert(s>=0);v.insert(it,{p,d,s});++count;}
        dirty=true;
        if(split&&(count>2*max(16,scaleAt)||3*count<scaleAt)){auto a=flat();build(a,true);return;}
        if(v.empty()){pieces.erase(pieces.begin()+i);return;}
        if(int(v.size())>2*B){Piece w;w.rows.assign(v.begin()+B,v.end());v.resize(B);pieces[i].rebuild();
            w.rebuild();pieces.insert(pieces.begin()+i+1,move(w));return;}
        if(split&&int(v.size())<B/2&&pieces.size()>1){
            int k=i?i-1:i;auto &x=pieces[k].rows;auto &y=pieces[k+1].rows;
            x.insert(x.end(),y.begin(),y.end());
            if(x.size()<=size_t(2*B)){pieces.erase(pieces.begin()+k+1);pieces[k].rebuild();return;}
            size_t mid=x.size()/2;y.assign(x.begin()+mid,x.end());x.resize(mid);
            pieces[k].rebuild();pieces[k+1].rebuild();return;}
        pieces[i].rebuild();
    }
    F fold(int k,Point*lo,Point*hi)const{bool whole=k==2&&!lo&&!hi;if(whole&&!dirty)return all;
        F f;Point*m[2]{};for(auto &p:pieces){
        if(hi&&!lessKey(p.rows.front().p,hi))break;
        f=compose(f,p.fold(k,lo,hi,m));}if(whole){all=f;dirty=false;}return f;}
};
struct Index {
    static inline int limit=128;static inline bool allBlocks=false;
    bool big=false;Cut tree;BlockCut array;
    void build(const vector<Item>&items){
        if(allBlocks||int(items.size())<=limit){array.build(items,allBlocks);return;}
        big=true;tree.root=Cut::build(items,0,int(items.size()));
    }
    void setValue(Point*p,int d,int side){
        if(big){tree.setValue(p,d,side);return;}
        array.set(p,d,side,allBlocks);
        if(!allBlocks&&array.count>limit){auto v=array.flat();array=BlockCut();build(v);}
    }
    int get(Point*p)const{return big?tree.get(p):array.get(p);}
    F fold(int k,Point*lo,Point*hi)const{
        return big?(tree.root?strictFold(tree.root->paths[k],lo,hi):F{}):array.fold(k,lo,hi);
    }
};

struct Seq {
    Seq* ch[2]{},*parent=nullptr;Point* slot=nullptr,*minimum=nullptr;
    Coord start=0,width=LIMIT;int size=1,live=0,depth=0,stamp=0;
    vector<Group> groups;Index cut;
    Group* find(int id){for(auto &g:groups)if(g.id==id)return &g;return nullptr;}
    Group& need(int id){auto g=find(id);if(g)return *g;groups.emplace_back(id);return groups.back();}
    const Record& record(int id,int d){static const Record nil;auto g=find(id);return g?g->rec[d]:nil;}
    Point* oldest(int id){const auto &s=record(id,0);return s.empty()?nullptr:*s.begin();}
    void prune(int id){for(size_t j=0;j<groups.size();++j)if(groups[j].id==id&&groups[j].rec[0].empty()&&groups[j].rec[1].empty()){
        if(j+1<groups.size())swap(groups[j],groups.back());
        groups.pop_back();return;}}
    void sync(){
        if(slot){minimum=slot->group?slot:nullptr;live=minimum!=nullptr;return;}
        size=ch[0]->size+ch[1]->size;live=ch[0]->live+ch[1]->live;minimum=minKey(ch[0]->minimum,ch[1]->minimum);
    }
};
struct Diff {vector<Point*> sub[2],add[2];};
struct Batch {bool used=false;vector<Point*> birth;};

struct Solver {
    Seq*root=nullptr;int micro=32,epochN=1,elapsed=0,stamp=0;
    long long rebuilds=0,rebuildSize=0,epochs=0,recolored=0,neighborChecks=0;
    bool audit=false;vector<Batch> batches;
    explicit Solver(int m):micro(m){}
    static void destroy(Seq*u,bool points){
        if(!u)return;
        if(u->slot){if(points)delete u->slot;}else{destroy(u->ch[0],points);destroy(u->ch[1],points);}
        delete u;
    }
    ~Solver(){destroy(root,true);}
    static void list(Seq*u,vector<Point*>&out,bool active=false){if(!u)return;
        if(u->slot){if(!active||u->slot->group)out.push_back(u->slot);return;}
        list(u->ch[0],out,active);list(u->ch[1],out,active);
    }
    static Point* kth(Seq*u,int rank){
        assert(u&&rank>=1&&rank<=u->live);
        while(!u->slot){int n=u->ch[0]->live;if(rank<=n)u=u->ch[0];else{rank-=n;u=u->ch[1];}}
        return u->slot;
    }
    static Point* rmq(Seq*u,Coord l,Coord r){
        if(!u->minimum||u->start>r||u->start+u->width<=l)return nullptr;
        if(u->slot)return l<=u->slot->pos&&u->slot->pos<=r?u->minimum:nullptr;
        if(l<=u->start&&u->start+u->width-1<=r)return u->minimum;
        return minKey(rmq(u->ch[0],l,r),rmq(u->ch[1],l,r));
    }
    static Point* smaller(Seq*u,Point*p,int d){
        if(!lessKey(u->minimum,p)||(d==0?u->start>=p->pos:u->start+u->width-1<=p->pos))return nullptr;
        if(u->slot)return further(p,u->slot,d)?u->slot:nullptr;
        auto q=smaller(u->ch[1-d],p,d);return q?q:smaller(u->ch[d],p,d);
    }
    struct Frame {Point*p;int left;};
    static void scan(Seq*u,Coord l,Coord r,Frame*st,int &height){
        if(!u->live||u->start>r||u->start+u->width<=l)return;
        if(!u->slot){scan(u->ch[0],l,r,st,height);scan(u->ch[1],l,r,st,height);return;}
        Point*p=u->slot;if(p->pos<l||p->pos>r)return;
        int last=0;
        while(height&&lessKey(p,st[height-1].p)){last=combineDP(st[--height].left,last);}
        st[height++]={p,last};
    }
    static int literal(Seq*u,Coord l,Coord r){
        Frame local[64];vector<Frame> large;Frame*st=local;
        if(u->size>64){large.resize(u->size);st=large.data();}
        int height=0;scan(u,l,r,st,height);
        int s=0;while(height)s=combineDP(st[--height].left,s);return s;
    }
    int query(Seq*u,Coord l,Coord r,bool leftGuard,bool rightGuard){
        if(!u||!u->live||l>r||u->start>r||u->start+u->width<=l)return 0;
        if(u->size<=micro||u->slot)return literal(u,l,r);
        if(l<=u->start)leftGuard=true;
        if(u->start+u->width-1<=r)rightGuard=true;
        if(l<=u->start&&u->start+u->width-1<=r)return u->cut.fold(2,nullptr,nullptr).a;
        if(r<u->ch[1]->start)return query(u->ch[0],l,r,leftGuard,rightGuard);
        if(l>=u->ch[1]->start)return query(u->ch[1],l,r,leftGuard,rightGuard);
        Point*k[2]={rmq(u->ch[0],l,r),rmq(u->ch[1],l,r)};
        if(!k[0]||!k[1])return query(u->ch[k[0]?0:1],l,r,leftGuard,rightGuard);
        int s[2];
        s[0]=leftGuard?u->cut.get(k[0]):query(u->ch[0],l,k[0]->pos-1,false,true);
        s[1]=rightGuard?u->cut.get(k[1]):query(u->ch[1],k[1]->pos+1,r,true,false);
        int i=lessKey(k[0],k[1])?0:1,j=1-i;auto &v=u->cut;
        F prefix=compose(unary(s[i]),v.fold(i,k[i],k[j]));
        F suffix=compose(unary(s[j]),v.fold(2,k[j],nullptr));
        return applyF(prefix,suffix.a);
    }
    int sideBound(Seq*u,Point*p,int d,Point*b){
        return d==0?query(u,b?b->pos+1:u->start,p->pos-1,true,true):
                    query(u,p->pos+1,b?b->pos-1:u->start+u->width-1,true,true);
    }
    int side(Seq*u,Point*p,int d){return sideBound(u,p,d,smaller(u,p,d));}
    void buildCut(Seq*u){
        if(u->size<=micro)return;
        vector<Item> items;vector<Point*> live,stack;int middle=0;bool twoLists=true;
        for(int d=0;d<2;++d){
            auto child=u->ch[d];live.clear();stack.clear();list(child,live,true);
            for(Point*p:live){
                int last=0;
                while(!stack.empty()&&lessKey(p,stack.back())){
                    auto x=stack.back();stack.pop_back();x->buildSide[1]=last;
                    last=combineDP(x->buildSide[0],last);
                }
                p->buildSide[0]=last;stack.push_back(p);
            }
            int last=0;while(!stack.empty()){auto x=stack.back();stack.pop_back();
                x->buildSide[1]=last;last=combineDP(x->buildSide[0],last);}
            if(child->groups.size()>1)twoLists=false;
            for(auto &g:child->groups)for(Point*p:g.rec[d])items.push_back({p,d,p->buildSide[d]});
            if(d==0)middle=int(items.size());
        }
        auto cmp=[](const auto&a,const auto&b){return lessKey(a.p,b.p);};
        if(twoLists){vector<Item> sorted;sorted.reserve(items.size());
            merge(items.begin(),items.begin()+middle,items.begin()+middle,items.end(),back_inserter(sorted),cmp);items.swap(sorted);}
        else sort(items.begin(),items.end(),cmp);
        u->cut.build(items);
    }
    static void copyGroup(Seq*u,int id,Group&g){
        if(u->slot){if(u->slot->group==id)for(auto &s:g.rec)s.insert(u->slot);return;}
        for(int d=0;d<2;++d){auto &s=g.rec[d];
            auto &far=u->ch[d]->record(id,d),&near=u->ch[1-d]->record(id,d);
            auto e=near.empty()?far.end():far.lower_bound(*near.begin());
            for(auto k=far.begin();k!=e;++k)s.insert(s.end(),*k);
            for(Point*p:near)s.insert(s.end(),p);
        }
    }
    static void fullGroups(Seq*u){
        if(u->slot){if(u->slot->group){int g=u->slot->group;copyGroup(u,g,u->need(g));}return;}
        for(auto c:u->ch)for(auto &g:c->groups)u->need(g.id);
        for(auto &g:u->groups)copyGroup(u,g.id,g);
    }
    Seq* build(const vector<Point*>&v,int l,int r,Seq*par,Coord st,Coord w,int dep){
        if(l==r)return nullptr;
        auto u=new Seq;u->parent=par;u->depth=dep;u->start=st;u->width=w;
        if(l+1==r){u->slot=v[l];v[l]->pos=st+w/2;v[l]->leaf=u;}
        else{int m=(l+r)/2;u->ch[0]=build(v,l,m,u,st,w/2,dep+1);u->ch[1]=build(v,m,r,u,st+w/2,w/2,dep+1);}
        u->sync();fullGroups(u);buildCut(u);return u;
    }
    static void relabel(const vector<Point*>&v,int l,int r,Coord st,Coord w,bool increase){
        if(l+1==r){Coord target=st+w/2;
            if(increase?v[l]->pos<target:v[l]->pos>target)v[l]->pos=target;
            return;}
        int m=(l+r)/2;
        if(increase){relabel(v,m,r,st+w/2,w/2,true);relabel(v,l,m,st,w/2,true);}
        else{relabel(v,l,m,st,w/2,false);relabel(v,m,r,st+w/2,w/2,false);}
    }
    void epoch(vector<Point*> v){
        vector<Point*> alive;alive.reserve(v.size());vector<Batch>().swap(batches);stamp=0;
        for(Point*p:v)if(p->group){p->group=1;alive.push_back(p);}
        destroy(root,false);root=nullptr;
        for(Point*p:v)if(!p->group)delete p;
        root=build(alive,0,int(alive.size()),nullptr,0,LIMIT,0);
        elapsed=0;epochN=max(1,int(alive.size()));++epochs;
    }
    void init(const vector<long long>&pri){vector<Point*>v;
        for(auto x:pri){auto p=new Point;p->priority=x;p->group=1;v.push_back(p);}epoch(move(v));}
    Point* newSlot(int rank){
        auto p=new Point;
        if(!root){vector<Point*>v{p};root=build(v,0,1,nullptr,0,LIMIT,0);return p;}
        bool append=rank==root->live+1;
        Seq*target;
        if(append){target=root;while(!target->slot)target=target->ch[1];}else target=kth(root,rank)->leaf;
        auto old=target->slot;
        vector<Point*>v=append?vector<Point*>{old,p}:vector<Point*>{p,old};
        auto par=target->parent;int dir=par&&par->ch[1]==target;
        auto u=build(v,0,2,par,target->start,target->width,target->depth);
        if(par)par->ch[dir]=u;else root=u;
        delete target;
        Seq*bad=nullptr;
        for(auto a=par;a;a=a->parent){auto size=a->size;a->sync();
            if(size<=micro&&a->size>micro)buildCut(a);
            if(4LL*max(a->ch[0]->size,a->ch[1]->size)>3LL*a->size)bad=a;
        }
        if(bad){
            vector<Point*>sub;sub.reserve(bad->size);list(bad,sub);
            auto bpar=bad->parent;int d=bpar&&bpar->ch[1]==bad;
            auto st=bad->start,w=bad->width;int dep=bad->depth;
            destroy(bad,false);
            // Each change of a live comparator coordinate preserves relative order,
            // including while an outside priority index still owns the same points.
            relabel(sub,0,int(sub.size()),st,w,false);relabel(sub,0,int(sub.size()),st,w,true);
            auto next=build(sub,0,int(sub.size()),bpar,st,w,dep);
            if(bpar)bpar->ch[d]=next;else root=next;
            ++rebuilds;rebuildSize+=int(sub.size());
        }
        return p;
    }
    void recolor(vector<Point*>&v,int to){
        if(v.empty())return;
        vector<vector<Seq*>> byDepth;++stamp;
        for(Point*p:v){p->group=to;
            for(auto u=p->leaf;u&&u->stamp!=stamp;u=u->parent){u->stamp=stamp;
                if(int(byDepth.size())<=u->depth)byDepth.resize(u->depth+1);
                byDepth[u->depth].push_back(u);
            }
        }
        recolored+=v.size();
        for(int h=int(byDepth.size())-1;h>=0;--h)for(auto u:byDepth[h]){
            Group fresh(to);copyGroup(u,to,fresh);
            int face=u->parent&&u->parent->ch[1]==u;
            bool hasCut=u->parent&&u->parent->size>micro;
            for(size_t j=0;j<u->groups.size();){
                Group&old=u->groups[j];
                if(old.id<2||old.id>=to){++j;continue;}
                if(hasCut)for(Point*p:old.rec[face])if(!fresh.rec[face].count(p))
                    u->parent->cut.setValue(p,face,-1);
                if(j+1<u->groups.size())swap(old,u->groups.back());
                u->groups.pop_back();
            }
            u->groups.push_back(move(fresh));
        }
    }
    void edit(Point*p,int id,bool insert){
        auto u=p->leaf;Diff f;Point* oldMin=u->oldest(id);
        p->group=insert?id:0;auto &g=u->need(id);
        for(int d=0;d<2;++d){if(insert){g.rec[d].insert(p);f.add[d].push_back(p);}
            else{g.rec[d].erase(p);f.sub[d].push_back(p);}}
        u->prune(id);u->sync();
        while(u->parent){
            Seq*a=u->parent;int face=a->ch[1]==u;auto sibling=a->ch[1-face];
            auto before=a->oldest(id),afterChild=u->oldest(id);a->sync();
            if(a->size>micro){
                for(Point*q:f.sub[face])a->cut.setValue(q,face,-1);
                for(Point*q:f.add[face])a->cut.setValue(q,face,side(u,q,face));
                for(auto &other:u->groups){
                    auto &rec=other.rec[face];auto it=rec.upper_bound(PosProbe{p->pos,face});
                    if(it!=rec.end()){
                        ++neighborChecks;auto q=*it;auto guard=smaller(u,q,face);
                        if(!further(guard,p,face))a->cut.setValue(q,face,sideBound(u,q,face,guard));
                    }
                }
            }
            Diff next;auto &grp=a->need(id);
            for(int d=0;d<2;++d){
                auto &rec=grp.rec[d];auto cut=face==d?sibling->oldest(id):nullptr;
                for(Point*q:f.sub[d])if(lessKey(q,cut)){assert(rec.count(q));rec.erase(q);next.sub[d].push_back(q);}
                for(Point*q:f.add[d])if(lessKey(q,cut)){rec.insert(q);next.add[d].push_back(q);}
                if(face!=d&&oldMin!=afterChild){
                    bool gains=lessKey(oldMin,afterChild);auto lo=gains?oldMin:afterChild,hi=gains?afterChild:oldMin;
                    auto &far=sibling->record(id,d);
                    auto end=hi?far.lower_bound(hi):far.end();
                    for(auto k=far.lower_bound(lo);k!=end;++k){auto q=*k;
                        if(gains){rec.insert(q);next.add[d].push_back(q);}
                        else{assert(rec.count(q));rec.erase(q);next.sub[d].push_back(q);}
                    }
                }
            }
            a->prune(id);oldMin=before;u=a;f=move(next);
        }
    }
    void born(Point*p,long long val){
        int j=0;vector<Point*> moved;
        while(j<int(batches.size())&&batches[j].used){for(Point*q:batches[j].birth)if(q->group==2+j)moved.push_back(q);
            batches[j]={};++j;}
        if(j==int(batches.size()))batches.emplace_back();
        int to=j+2;recolor(moved,to);p->priority=val;edit(p,to,true);
        moved.push_back(p);batches[j].used=true;batches[j].birth=move(moved);
    }
    void finished(){
        ++elapsed;int n=root?root->live:0;
        if(elapsed>=epochN||2LL*n<epochN||n>2LL*epochN){vector<Point*>v;list(root,v);epoch(move(v));}
    }
    void insert(int i,long long v){auto p=newSlot(i);born(p,v);finished();}
    void erase(int i){auto p=kth(root,i);edit(p,p->group,false);finished();}
    void change(int i,long long v){auto p=kth(root,i);if(p->priority!=v){edit(p,p->group,false);born(p,v);}finished();}
    int ask(int l,int r){
        if(l==1&&r==root->live)return (root->size<=micro?literal(root,0,LIMIT):root->cut.fold(2,nullptr,nullptr).a)/2;
        return query(root,kth(root,l)->pos,kth(root,r)->pos,false,false)/2;
    }
    void checkNode(Seq*u){
        if(!u)return;
        vector<Point*>p;list(u,p,true);
        for(auto &g:u->groups)for(int d=0;d<2;++d){
            vector<Point*>w;Point*best=nullptr;
            for(int j=0;j<int(p.size());++j){auto x=d?p[j]:p[p.size()-1-j];
                if(x->group==g.id&&lessKey(x,best)){w.push_back(x);best=x;}}
            reverse(w.begin(),w.end());assert(vector<Point*>(g.rec[d].begin(),g.rec[d].end())==w);
        }
        for(auto x:p)assert(u->find(x->group));
        if(u->size>micro){
            assert(u->cut.fold(2,nullptr,nullptr).a==literal(u,u->start,u->start+u->width-1));
            for(int d=0;d<2;++d)for(auto &g:u->ch[d]->groups)for(auto x:g.rec[d]){
                auto b=smaller(u->ch[d],x,d);
                int v=d?literal(u->ch[d],x->pos+1,b?b->pos-1:LIMIT):literal(u->ch[d],b?b->pos+1:0,x->pos-1);
                assert(v==u->cut.get(x)&&v==side(u->ch[d],x,d));
            }
        }
        if(!u->slot){checkNode(u->ch[0]);checkNode(u->ch[1]);}
    }
};

struct Inventory {
    long long nodes=0,leaves=0,groups=0,records=0,indexNodes=0,ropeNodes=0,blocks=0,items=0,bytes=0;
    unordered_set<const Rope*> seen;unordered_set<const PackedPath*> packs;long long packedPaths=0;
    void rope(const Rope*p){if(!p||!seen.insert(p).second)return;
        ++ropeNodes;bytes+=sizeof(std::_Sp_counted_ptr_inplace<Rope,allocator<void>,__gnu_cxx::_S_atomic>);
        if(p->packed&&packs.insert(p->packed.get()).second){auto &q=*p->packed;++packedPaths;
            bytes+=sizeof(std::_Sp_counted_ptr_inplace<PackedPath,allocator<void>,__gnu_cxx::_S_atomic>)+q.items.capacity()*sizeof(Item)
                +(q.lastReset.capacity()+q.suffix.capacity())*sizeof(int);}
        rope(p->l.get());rope(p->r.get());}
    void cut(Cut::V*u){if(!u)return;
        ++indexNodes;bytes+=sizeof(Cut::V)+u->rows.capacity()*sizeof(Item);for(auto &p:u->paths)rope(p.get());cut(u->l);cut(u->r);}
    void scan(Seq*u){
        if(!u)return;
        ++nodes;bytes+=sizeof(Seq);if(u->slot){++leaves;bytes+=sizeof(Point);}
        bytes+=u->groups.capacity()*sizeof(Group);groups+=u->groups.size();
        for(auto &g:u->groups)for(auto &r:g.rec){records+=r.size();bytes+=r.bytes();}
        cut(u->cut.tree.root);auto &parts=u->cut.array.pieces;
        blocks+=parts.size();bytes+=parts.capacity()*sizeof(Piece);
        for(auto &b:parts){items+=b.rows.size();bytes+=b.rows.capacity()*sizeof(Item);
            for(auto &p:b.paths)bytes+=p.items.capacity()*sizeof(Item)
                +(p.suffix.capacity()+p.lastReset.capacity())*sizeof(int);}
        if(!u->slot){scan(u->ch[0]);scan(u->ch[1]);}
    }
};

int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    bool interactive=true,audit=false,stats=false,ack=false;int micro=32,every=0;
    for(int j=1;j<argc;++j){string s=argv[j];
        if(s=="--bucket"&&j+1<argc)Cut::bucket=max(1,stoi(argv[++j]));
        else if(s=="--blocks")Index::allBlocks=true;
        else if(s=="--factor"&&j+1<argc)BlockCut::factor=stod(argv[++j]);
        else if(s=="--cut-limit"&&j+1<argc)Index::limit=max(0,stoi(argv[++j]));
        else if(s=="--stats-step"&&j+1<argc){every=max(1,stoi(argv[++j]));stats=true;}
        else if(s=="--ack")ack=true;
        else if(s=="--interactive")interactive=true;else if(s=="--audit")audit=true;
        else if(s=="--stats")stats=true;else if(s=="--micro"&&j+1<argc)micro=max(1,stoi(argv[++j]));
        else throw runtime_error("unknown option");}
    int n,q;if(!(cin>>n>>q))return 0;vector<long long> initial(n);
    for(auto&v:initial)cin>>v;
    Solver t(micro);t.init(initial);vector<long long>().swap(initial);if(audit)t.checkNode(t.root);
    Inventory peak;int sampleTime=-1;
    auto sample=[&](int tm){Inventory s;s.scan(t.root);s.bytes+=t.batches.capacity()*sizeof(Batch);
        for(auto &b:t.batches)s.bytes+=b.birth.capacity()*sizeof(Point*);
        if(s.bytes>peak.bytes){s.seen.clear();s.seen.rehash(0);s.packs.clear();s.packs.rehash(0);peak=move(s);sampleTime=tm;}};
    if(every)sample(-1);
    for(int j=0;j<q;++j){int i;char c;cin>>c>>i;
        if(c=='Q'){int r;cin>>r;cout<<t.ask(i,r)<<'\n';if(interactive)cout.flush();}
        else if(c=='D')t.erase(i);
        else if(c=='C'||c=='I'){long long v;cin>>v;if(c=='I')t.insert(i,v);else t.change(i,v);}
        else throw runtime_error("unknown operation");
        if(ack&&c!='Q'){cout<<"OK\n";cout.flush();}
        if(audit)t.checkNode(t.root);
        if(every&&(j%every==0||j+1==q))sample(j);
    }
    if(stats)cerr<<"{\"scapegoat_rebuilds\":"<<t.rebuilds<<",\"scapegoat_leaves\":"<<t.rebuildSize
        <<",\"epochs\":"<<t.epochs<<",\"recolored\":"<<t.recolored<<",\"neighbors\":"<<t.neighborChecks
        <<",\"cut_pulls\":"<<Cut::pulls<<",\"skipped_bucket_weight\":"<<Cut::hiddenBucket<<",\"skipped_upper_weight\":"<<Cut::hiddenHigher<<",\"cut_changes\":"<<Cut::changes<<",\"sampled_payload_bytes\":"<<peak.bytes<<",\"at\":"<<sampleTime
        <<",\"seq_nodes\":"<<peak.nodes<<",\"physical_leaves\":"<<peak.leaves<<",\"cohort_headers\":"<<peak.groups
        <<",\"record_entries\":"<<peak.records<<",\"priority_nodes\":"<<peak.indexNodes<<",\"distinct_rope_nodes\":"<<peak.ropeNodes
        <<",\"packed_paths\":"<<peak.packedPaths<<",\"array_pieces\":"<<peak.blocks<<",\"array_rows\":"<<peak.items<<"}\n";
}
