#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;

using W=__int128_t;
const W P=W(1)<<65;
const W MASK=P-1;
const W NEG=-(W(1)<<120);
W phase(W x){return x&MASK;}
W base(W x){return x-phase(x);}
W tau(long long x){return W(x)-W(LLONG_MIN)+1;}
W resetAt(W x,W a,W b){return max(x,b+base(x-a));}

struct Arc {W l=0,r=0,c=0;bool nonempty()const{return l<r;}};
struct Angular {
    struct Max {W exact,prefix;};
    struct A {
        A *l=nullptr,*r=nullptr;int height=1;
        W hi;uint64_t mask=0;
        vector<Max> value;
        explicit A(W k):hi(k){}
    };
    A*root=nullptr;
    explicit Angular(int=0){}
    Angular(const Angular&)=delete;
    Angular& operator=(const Angular&)=delete;
    static void drop(A*u){if(u){drop(u->l);drop(u->r);delete u;}}
    ~Angular(){drop(root);}
    static int rank(uint64_t x){return __builtin_popcountll(x);}
    static W upto(const A*u,int i){
        auto bits=u->mask&((uint64_t(1)<<(i+1))-1);
        return bits?u->value[rank(bits)-1].prefix:NEG;
    }
    static void point(A*u,int i,W v){
        uint64_t bit=uint64_t(1)<<i;int j=rank(u->mask&(bit-1));
        if(v==NEG){assert(u->mask&bit);u->mask^=bit;u->value.erase(u->value.begin()+j);}
        else if(u->mask&bit)u->value[j].exact=v;
        else{u->mask|=bit;u->value.insert(u->value.begin()+j,Max{v,NEG});}
        W p=j?u->value[j-1].prefix:NEG;
        for(;j<int(u->value.size());++j){p=max(p,u->value[j].exact);u->value[j].prefix=p;}
    }
    static void pull(A*u){
        auto a=u->l,b=u->r;
        u->hi=b->hi;u->height=1+max(a->height,b->height);u->mask=a->mask|b->mask;
        u->value.resize(rank(u->mask));int i=0,j=0,k=0;W p=NEG;
        for(auto m=u->mask;m;m&=m-1){auto bit=m&(-m);W v=NEG;
            if(a->mask&bit)v=a->value[i++].exact;
            if(b->mask&bit)v=max(v,b->value[j++].exact);
            p=max(p,v);u->value[k++]={v,p};
        }
    }
    static A* rotate(A*u,bool left){
        A*v=left?u->r:u->l;
        if(left){u->r=v->l;v->l=u;}else{u->l=v->r;v->r=u;}
        pull(u);pull(v);return v;
    }
    static A* setAt(A*u,W s,int layer,W v){
        if(!u){assert(v!=NEG);u=new A(s);point(u,layer,v);return u;}
        if(!u->l){
            if(s==u->hi){
                point(u,layer,v);
                if(!u->mask){delete u;return nullptr;}
                return u;
            }
            assert(v!=NEG);A*w=new A(s);point(w,layer,v);A*t=new A(0);
            t->l=s<u->hi?w:u;t->r=s<u->hi?u:w;pull(t);return t;
        }
        if(s<=u->l->hi)u->l=setAt(u->l,s,layer,v);else u->r=setAt(u->r,s,layer,v);
        if(!u->l||!u->r){auto child=u->l?u->l:u->r;delete u;return child;}
        pull(u);int d=u->r->height-u->l->height;
        if(d>1){if(u->r->l->height>u->r->r->height)u->r=rotate(u->r,false);return rotate(u,true);}
        if(d< -1){if(u->l->r->height>u->l->l->height)u->l=rotate(u->l,true);return rotate(u,false);}
        return u;
    }
    void set(W s,int layer,W v){root=setAt(root,s,layer,v);}
    W eval(int layer,W x)const{
        if(!root||!layer)return x;
        W s=phase(x),a=NEG,b=NEG;A*u=root;
        while(u->l){
            if(s<u->l->hi){b=max(b,upto(u->r,layer));u=u->l;}
            else {a=max(a,upto(u->l,layer));u=u->r;}
        }
        if(u->hi<=s)a=max(a,upto(u,layer));else b=max(b,upto(u,layer));
        return max(x,base(x)+max(a,b-P));
    }
    static void inventory(A*u,long long& nodes,long long& slots) {
        if(!u)return;
        ++nodes;slots+=u->value.capacity();inventory(u->l,nodes,slots);inventory(u->r,nodes,slots);
    }
};
using Tab=map<W,W>; // phase s -> value at the representative input s
struct Tri {
    uint64_t mask=0;vector<Tab> t;
    void init(uint64_t bits){mask=bits;t.resize(__builtin_popcountll(mask));}
    int index(int a)const{return __builtin_popcountll(mask&((uint64_t(1)<<(a+1))-1))-1;}
    Tab& at(int a){assert(mask&(uint64_t(1)<<a));return t[index(a)];}
    const Tab& get(int a)const{static const Tab nil;int j=index(a);return j<0?nil:t[j];}
};
struct Layer {Tab p[2];Tri tri[2];};
using Key=pair<long long,int>;
constexpr int MAX_MICRO=24;
static int literalLimit=8;
struct Node {
    Node *ch[2]{},*parent=nullptr;
    Key high{};
    long long l=0,r=0;int id=0,group=0,depth=0,size=1,stamp=-1;
    bool live=false;
    uint64_t mask=0;
    vector<unique_ptr<Layer>> layers;
    vector<Node*> word;
    Angular ang[2];
    explicit Node(int H,bool isLeaf=false):layers(isLeaf?0:H),ang{Angular(H),Angular(H)}{}
    bool leaf()const{return ch[0]==nullptr;}
};
struct Mix {Node*L;Node*R;int d,i,j;}; // R_j after L_i
struct Batch {int capacity=0;vector<Node*> birth;};
struct Rec {long long l,r;Node*leaf;};
using Changes=array<vector<Arc>,2>;
struct Stats {
    long long nodes=0,leaves=0,layers=0,diag=0,tri=0,shells=0,angular=0,slots=0,layerSlots=0;
    int depth=0;long long wordSlots=0;
};
struct Online {
    Node* root=nullptr;
    map<int,Rec> active;
    vector<Batch> groups;
    int H=0,epochSize=0,elapsed=0,serial=0,empties=0;
    long long rebuiltLeaves=0,rebuilds=0,epochs=0,recordChecks=0,segScans=0,sourceSlices=0;
    bool audit=false;
    static void destroy(Node*u,bool leaves){if(!u)return;if(u->leaf()){if(leaves)delete u;return;}destroy(u->ch[0],leaves);destroy(u->ch[1],leaves);delete u;}
    ~Online(){destroy(root,true);}
    int top()const{return int(groups.size())-1;}
    static W val(Node*u,int d,int i,W x){
        if(!i)return x;
        if(!u->leaf()){
            if(u->word.empty())return u->ang[d].eval(i,x);
            int n=int(u->word.size());for(int j=0;j<n;++j){auto v=u->word[d?n-1-j:j];
                if(v->live&&v->group<=i){auto [a,b]=atom(v,d);x=resetAt(x,a,b);}}
            return x;
        }
        if(!u->live||u->group>i)return x;
        auto [a,b]=atom(u,d);return resetAt(x,a,b);
    }
    static W inv(Node*u,int d,int i,W y){return -val(u,d^1,i,-y);}
    static W eval(Mix m,W x){return val(m.R,m.d,m.j,val(m.L,m.d,m.i,x));}
    static W invert(Mix m,W y){return inv(m.L,m.d,m.i,inv(m.R,m.d,m.j,y));}
    static Mix mix(Node*u,int d,int a,int b){return {u->ch[d],u->ch[d^1],d,a,b};}
    static const Tab& diag(Node*u,int d,int i){
        static const Tab nil;return !u->leaf()&&i&&u->layers[i]?u->layers[i]->p[d]:nil;
    }
    static void assignOne(Tab&t,W u,W c){t[phase(u)]=c-base(u);}
    void store(Node*u,int d,int i,bool diagonal,Tab&t,W x,W c){
        W s=phase(x),v=c-base(x);auto it=t.find(s);
        if(it!=t.end()&&it->second==v)return;
        if(diagonal&&it!=t.end())dropCorner(u,d,i,t,it);
        t[s]=v;
        if(diagonal){
            auto &other=u->layers[i]->p[d^1];assignOne(other,-c,-x);
            u->ang[d].set(s,i,v);u->ang[d^1].set(phase(-c),i,-x-base(-c));
        }
    }
    void dropCorner(Node*u,int d,int i,Tab&t,Tab::iterator it){
        W s=it->first,c=it->second;auto &other=u->layers[i]->p[d^1];
        auto k=other.find(phase(-c));assert(k!=other.end()&&k->second==-s-base(-c));
        other.erase(k);t.erase(it);u->ang[d].set(s,i,NEG);u->ang[d^1].set(phase(-c),i,NEG);
    }
    void candidate(Node*u,int d,int i,bool diagonal,Tab&t,Mix x,Mix y,W c){
        ++recordChecks;W a=invert(x,c);
        if(eval(x,a)==c&&eval(y,a)<c)store(u,d,i,diagonal,t,a,c);
    }
    template<class Inverse,class Visit>
    void segments(const Tab&t,W l,W r,Inverse bgInv,Visit visit){
        if(t.empty()||l>=r)return;
        assert(r-l<=P);W q=base(l);auto it=t.upper_bound(phase(l));
        if(it==t.begin()){it=t.end();q-=P;}--it;
        for(;;){
            W s=q+it->first,c=q+it->second;
            auto nx=next(it);W nq=q;if(nx==t.end()){nx=t.begin();nq+=P;}
            W bound=nq+nx->first;
            W begin=max(l,s),end=min(min(r,bound),bgInv(c));++segScans;
            if(begin<end)visit(Arc{begin,end,c});
            if(bound>=r)break;
            it=nx;q=nq;
        }
    }
    struct TinyCorner {W s,c;};
    static int tinyCorners(Node*u,int d,int i,array<TinyCorner,MAX_MICRO>& out){
        if(!(u->mask&(uint64_t(1)<<i)))return 0;
        int n=0;
        for(auto v:u->word)if(v->live&&v->group<=i){W s=phase(atom(v,d).first),c=val(u,d,i,s);
            if(c>val(u,d,i-1,s)&&val(u,d,i,s-1)<c)out[n++]={s,c};}
        sort(out.begin(),out.begin()+n,[](auto a,auto b){return a.s<b.s;});
        return int(unique(out.begin(),out.begin()+n,[](auto a,auto b){return a.s==b.s;})-out.begin());
    }
    template<class Visit>
    void fromChild(Node*u,int d,int i,W l,W r,Visit f){
        if(u->leaf()){
            if(!u->live||u->group!=i)return;
            auto [a,b]=atom(u,d);W k=base(l-a);
            for(W x=a+k,y=b+k;x<r;x+=P,y+=P){
                W s=max(x,l),e=min(y,r);++segScans;if(s<e)f(Arc{s,e,y});
            }
            return;
        }
        if(!u->word.empty()){
            if(l>=r)return;
            array<TinyCorner,MAX_MICRO> z;int n=tinyCorners(u,d,i,z);if(!n)return;
            int k=0;while(k<n&&z[k].s<=phase(l))++k;
            W lift=base(l);if(!k){k=n;lift-=P;}--k;
            for(;;){int next=k+1;W later=lift;if(next==n){next=0;later+=P;}
                W bound=later+z[next].s,c=lift+z[k].c;
                W a=max(l,lift+z[k].s),b=min(r,min(bound,inv(u,d,i-1,c)));++segScans;
                if(a<b)f(Arc{a,b,c});
                if(bound>=r)break;
                k=next;lift=later;
            }
            return;
        }
        segments(diag(u,d,i),l,r,[&](W c){return inv(u,d,i-1,c);},f);
    }
    void eraseArc(Node*u,int d,int i,bool diagonal,Tab&t,Arc a){
        if(!a.nonempty())return;
        W q=base(a.l);auto it=t.lower_bound(phase(a.l));
        if(it==t.end()){it=t.begin();q+=P;}
        while(it!=t.end()&&q+it->first<a.r){
            auto old=it++;if(diagonal)dropCorner(u,d,i,t,old);else t.erase(old);
            if(t.empty())return;
            if(it==t.end()){it=t.begin();q+=P;}
        }
    }
    static Arc pullArc(Mix m,bool editLeft,const Changes&delta){
        Arc a=delta[m.d][editLeft?m.i:m.j];if(!a.nonempty())return {};
        if(editLeft){a.c=val(m.R,m.d,m.j,a.c);return a;}
        a.l=inv(m.L,m.d,m.i,a.l);a.r=inv(m.L,m.d,m.i,a.r);
        return a.l<a.r?a:Arc{};
    }
    // A triangle is owned in one orientation only. A diagonal is repaired in
    // the orientation where the changed position child comes first.
    void table(Node*u,int d,int i,int a,bool diagonal,bool build,bool editLeft,const Changes*delta){
        Layer& layer=*u->layers[i];Tab&t=diagonal?layer.p[d]:layer.tri[d].at(a);
        Mix x=mix(u,d,diagonal?i:a,i);
        Mix y=mix(u,d,diagonal?i-1:a,i-1);
        Arc upper,lower;
        if(!build){
            upper=pullArc(x,editLeft,*delta);lower=pullArc(y,editLeft,*delta);
            if(!upper.nonempty()&&!lower.nonempty())return;
            eraseArc(u,d,i,diagonal,t,upper);
        }
        auto add=[&](W c){candidate(u,d,i,diagonal,t,x,y,c);};
        if(build||upper.nonempty()){
            if(!diagonal&&(build||!editLeft)){
                auto region=build?Arc{0,P,0}:(*delta)[d][i];
                fromChild(x.R,d,i,region.l,region.r,[&](Arc z){
                    W l=inv(x.L,d,a,z.l),r=inv(x.L,d,a,z.r);
                    if(l<r)add(z.c);
                });
            }else{
                int cLayer=diagonal?i:a;
                assert(cLayer>=1);
                W l=build?0:upper.l,r=build?P:upper.r,cur=l;
                Mix sub=mix(u,d,cLayer-1,i-1);
                const Tab&aux=layer.tri[d].get(cLayer-1);
                auto gap=[&](W g,W h){
                    segments(aux,g,h,[&](W c){return invert(sub,c);},[&](Arc z){++sourceSlices;add(z.c);});
                };
                fromChild(x.L,d,cLayer,l,r,[&](Arc z){
                    gap(cur,z.l);W c=val(x.R,d,i,z.c);
                    if(diagonal){if(z.l<invert(y,c))add(c);}
                    else if(val(x.R,d,i-1,z.c)<c)add(c);
                    cur=z.r;
                });
                gap(cur,r);
            }
        }
        if(!build){
            if(upper.nonempty())add(eval(x,upper.r));
            if(lower.nonempty())add(lower.c);
        }
    }
    static pair<W,W> atom(Node*u,int d) {
        W a=-tau(u->l),b=P-tau(u->r);return d?make_pair(-b,-a):make_pair(a,b);
    }
    void buildLayer(Node*u,int i){
        if(u->leaf()||!u->word.empty())return;
        assert(!u->layers[i]);
        if(!(u->mask&(uint64_t(1)<<i)))return;
        u->layers[i]=make_unique<Layer>();
        for(int d=0;d<2;++d){
            uint64_t topBit=uint64_t(1)<<i;
            uint64_t bits=u->ch[1-d]->mask&topBit?(1|(u->ch[d]->mask&(topBit-1))):0;
            u->layers[i]->tri[d].init(bits);
            for(auto m=bits;m;m&=m-1)table(u,d,i,__builtin_ctzll(m),false,true,false,nullptr);
        }
        table(u,0,i,0,true,true,true,nullptr);
    }
    void dropLayers(Node*u,int idx){
        if(u->leaf()||!u->word.empty())return;
        for(int i=idx;i<H;++i)if(u->layers[i]){
            for(auto [s,v]:u->layers[i]->p[0]){u->ang[0].set(s,i,NEG);u->ang[1].set(phase(-v),i,NEG);}
            u->layers[i].reset();
        }
    }
    static void refresh(Node*u){
        if(u->leaf()){u->mask=u->live?(uint64_t(1)<<u->group):0;return;}
        u->size=u->ch[0]->size+u->ch[1]->size;
        u->high=u->ch[1]->high;u->mask=u->ch[0]->mask|u->ch[1]->mask;
    }
    void setupWord(Node*u){
        if(u->size<=literalLimit){u->word.clear();flatten(u,u->word);
            if(!u->layers.empty())vector<unique_ptr<Layer>>().swap(u->layers);
        }else if(!u->word.empty()){vector<Node*>().swap(u->word);u->layers.resize(H);
            for(int i=1;i<=top();++i)buildLayer(u,i);}
    }
    Node* balanced(vector<Node*>&leaves,int l,int r,Node*parent,int depth){
        if(l==r)return nullptr;
        if(l+1==r){auto v=leaves[l];v->parent=parent;v->depth=depth;return v;}
        int mid=(l+r)/2;auto u=new Node(H);u->depth=depth;u->parent=parent;
        u->ch[0]=balanced(leaves,l,mid,u,depth+1);u->ch[1]=balanced(leaves,mid,r,u,depth+1);
        refresh(u);setupWord(u);
        for(int i=1;i<=top();++i)buildLayer(u,i);
        return u;
    }
    Node* makeLeaf(int id,long long l,long long r){
        auto u=new Node(H,true);u->id=id;u->l=l;u->r=r;u->high={r,id};return u;
    }
    static void flatten(Node*u,vector<Node*>&out){
        if(u->leaf())out.push_back(u);else{flatten(u->ch[0],out);flatten(u->ch[1],out);}
    }
    void epoch(){
        ++epochs;destroy(root,true);root=nullptr;vector<Batch>().swap(groups);
        epochSize=max(1,int(active.size()));elapsed=0;serial=0;
        H=4;for(long long n=1;n<2LL*epochSize+2;n*=2)++H;
        if(H>=63)throw runtime_error("layer index too large");
        groups.resize(2);
        vector<Node*> leaves;
        for(auto &[id,rec]:active)if(rec.l<rec.r){
            auto v=makeLeaf(id,rec.l,rec.r);rec.leaf=v;v->live=true;v->group=1;
            refresh(v);buildLayer(v,1);leaves.push_back(v);
        }
        sort(leaves.begin(),leaves.end(),[](auto a,auto b){return a->high<b->high;});
        groups[1].birth=leaves;groups[1].capacity=int(leaves.size());
        root=balanced(leaves,0,int(leaves.size()),nullptr,0);
    }
    void rebuild(Node*u){
        ++rebuilds;rebuiltLeaves+=u->size;auto p=u->parent;int depth=u->depth;
        int side=p&&p->ch[1]==u;
        vector<Node*> leaves;leaves.reserve(u->size);flatten(u,leaves);
        destroy(u,false);auto v=balanced(leaves,0,int(leaves.size()),p,depth);
        if(p)p->ch[side]=v;else root=v;
    }
    void insertEmpty(Node*v){
        if(!root){root=v;return;}
        Node*u=root;while(!u->leaf())u=u->ch[u->ch[0]->high<v->high];
        auto p=u->parent;int side=p&&p->ch[1]==u;
        auto join=new Node(H);join->parent=p;join->depth=u->depth;
        if(p)p->ch[side]=join;else root=join;
        bool first=v->high<u->high;join->ch[0]=first?v:u;join->ch[1]=first?u:v;
        u->parent=v->parent=join;u->depth=v->depth=join->depth+1;refresh(join);setupWord(join);
        for(int i=1;i<=top();++i)buildLayer(join,i);
        Node*bad=nullptr;
        for(auto w=p;w;w=w->parent){refresh(w);setupWord(w);if(4LL*max(w->ch[0]->size,w->ch[1]->size)>3LL*w->size)bad=w;}
        if(bad)rebuild(bad);
    }
    void insert(int id,long long l,long long r){
        if(l>r||active.count(id))throw runtime_error("invalid insert");
        if(l==r){active.emplace(id,Rec{l,r,nullptr});++empties;return;}
        auto v=makeLeaf(id,l,r);active.emplace(id,Rec{l,r,v});insertEmpty(v);
        Batch b;b.capacity=1;b.birth.push_back(v);
        while(top()>1&&groups.back().capacity==b.capacity){
            auto&old=groups.back();b.birth.insert(b.birth.end(),old.birth.begin(),old.birth.end());
            b.capacity*=2;groups.pop_back();
        }
        int idx=top()+1;if(idx>=H)throw runtime_error("epoch capacity");
        ++serial;vector<Node*> touched;
        for(auto z:b.birth)for(Node*w=z;w&&w->stamp!=serial;w=w->parent){w->stamp=serial;touched.push_back(w);}
        for(auto w:touched)dropLayers(w,idx);
        v->live=true;for(auto w:b.birth)if(w->live)w->group=idx;
        groups.push_back(move(b));
        sort(touched.begin(),touched.end(),[](auto x,auto y){return x->depth>y->depth;});
        for(auto w:touched){refresh(w);buildLayer(w,idx);}
    }
    void erase(int id){
        auto it=active.find(id);if(it==active.end())throw runtime_error("invalid erase");
        Node*w=it->second.leaf;active.erase(it);if(!w){--empties;return;}
        int g=w->group;
        Changes delta,nx;for(int d=0;d<2;++d){
            delta[d].resize(top()+1);nx[d].resize(top()+1);
            auto [a,b]=atom(w,d);for(int i=g;i<=top();++i)delta[d][i]={a,b,b};
        }
        dropLayers(w,g);w->live=false;refresh(w);
        for(auto u=w->parent;u;w=u,u=u->parent){
            int first=u->ch[1]==w?1:0;
            for(int i=1;i<=top();++i)for(int d=0;d<2;++d)nx[d][i]=pullArc(mix(u,d,i,i),d==first,delta);
            for(int i=g;i<=top();++i)if(u->word.empty()&&u->layers[i]){
                for(int d=0;d<2;++d)for(auto m=u->layers[i]->tri[d].mask;m;m&=m-1)
                    table(u,d,i,__builtin_ctzll(m),false,false,d==first,&delta);
                table(u,first,i,0,true,false,true,&delta);
            }
            refresh(u);delta.swap(nx);
        }
    }
    int count()const{
        if(!root)return empties;
        W x=val(root,0,top(),0);return empties+int((x+P-1)/P);
    }
    void finish(){
        ++elapsed;int n=int(active.size());
        if(elapsed>=epochSize||2LL*n<epochSize||n>2LL*epochSize)epoch();
    }
    void stats(Node*u,Stats&s)const{
        if(!u)return;
        ++s.nodes;s.leaves+=u->leaf();s.depth=max(s.depth,u->depth);
        s.layerSlots+=u->layers.capacity();s.wordSlots+=u->word.capacity();
        for(int d=0;d<2;++d)Angular::inventory(u->ang[d].root,s.angular,s.slots);
        for(auto &lp:u->layers)if(lp){
            ++s.layers;for(int d=0;d<2;++d){
                s.diag+=lp->p[d].size();s.shells+=1+lp->tri[d].t.size();
                for(auto &t:lp->tri[d].t)s.tri+=t.size();
            }
        }
        if(!u->leaf()){stats(u->ch[0],s);stats(u->ch[1],s);}
    }
    // Optional oracle checks every layer/mixture on a dense set of symbolic
    // endpoint neighbours. It is disabled on the measured data path.
    void check()const;
};

void Online::check()const {
    if(!root)return;
    vector<Node*> nodes{root};
    while(!nodes.empty()){
        Node*u=nodes.back();nodes.pop_back();
        vector<Node*> all;flatten(u,all);vector<W> ph{0,P-1};
        for(auto v:all){for(W x:{tau(v->l),tau(v->r)}){ph.push_back(x);ph.push_back(phase(-x));}}
        sort(ph.begin(),ph.end());ph.erase(unique(ph.begin(),ph.end()),ph.end());
        auto run=[&](const vector<Node*>& a,int d,int i,W x){
            if(d==0){for(auto v:a)if(v->live&&v->group<=i){auto [p,q]=atom(v,d);x=resetAt(x,p,q);}}
            else{for(auto it=a.rbegin();it!=a.rend();++it){auto v=*it;if(v->live&&v->group<=i){auto [p,q]=atom(v,d);x=resetAt(x,p,q);}}}
            return x;
        };
        vector<Node*> halves[2];if(!u->leaf()){
            flatten(u->ch[0],halves[0]);flatten(u->ch[1],halves[1]);
            nodes.push_back(u->ch[0]);nodes.push_back(u->ch[1]);
        }
        for(int d=0;d<2;++d)for(int i=1;i<=top();++i){
            auto verify=[&](int a,bool isDiag){
                Tab expected;
                auto at=[&](int j,W x){
                    if(isDiag)return run(all,d,j,x);
                    return run(halves[1-d],d,j,run(halves[d],d,a,x));
                };
                for(W s:ph){
                    W f=at(i,s),pre=at(i,s-1);
                    if(isDiag&&(f!=val(u,d,i,s)||pre!=val(u,d,i,s-1)))
                        throw runtime_error("angular point mismatch");
                    if(f>at(i-1,s)&&pre<f)expected[s]=f;
                }
                const Tab* tab=nullptr;
                if(u->leaf()){
                    Tab one;if(u->live&&u->group==i){auto [a,b]=atom(u,d);assignOne(one,a,b);}
                    if(one!=expected)throw runtime_error("literal leaf mismatch");
                    return;
                }
                if(!u->word.empty()){
                    if(isDiag){array<TinyCorner,MAX_MICRO> cc;int n=tinyCorners(u,d,i,cc);Tab got;
                        for(int k=0;k<n;++k)got[cc[k].s]=cc[k].c;
                        if(got!=expected)throw runtime_error("micro diagonal mismatch");}
                    return;
                }
                if(u->layers[i])tab=isDiag?&u->layers[i]->p[d]:&u->layers[i]->tri[d].get(a);
                if((!tab&&!expected.empty())||(tab&&*tab!=expected))
                    throw runtime_error("canonical corner table mismatch");
            };
            verify(0,true);
            if(!u->leaf())for(int a=0;a<i;++a)verify(a,false);
        }
    }
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    bool audit=false,flush=true;int every=0;
    for(int i=1;i<argc;++i){
        string op=argv[i];if(op=="--audit")audit=true;else if(op=="--interactive")flush=true;
        else if(op=="--micro"&&i+1<argc)literalLimit=max(1,min(MAX_MICRO,stoi(argv[++i])));
        else if(op=="--stats-step"&&i+1<argc)every=stoi(argv[++i]);else throw runtime_error("unknown option");
    }
    int n,q;if(!(cin>>n>>q))return 0;
    Online ds;int nextId=0;
    for(int i=0;i<n;++i){long long l,r;cin>>l>>r;if(l>r)throw runtime_error("bad endpoints");
        ds.active[++nextId]={l,r,nullptr};ds.empties+=l==r;}
    ds.epoch();if(audit)ds.check();
    Stats peak;long long bytes=0;int peakT=-1,peakH=0;
    auto sample=[&](int t){Stats s;ds.stats(ds.root,s);
        long long total=s.nodes*sizeof(Node)+s.wordSlots*sizeof(Node*)+s.layerSlots*sizeof(unique_ptr<Layer>)+s.layers*sizeof(Layer)
            +(s.shells-2*s.layers)*sizeof(Tab)+(s.diag+s.tri)*sizeof(std::_Rb_tree_node<pair<const W,W>>)
            +s.angular*sizeof(Angular::A)+s.slots*sizeof(Angular::Max);
        if(total>bytes){bytes=total;peak=s;peakH=ds.H;peakT=t;}
    };
    if(every)sample(-1);
    for(int t=0;t<q;++t){
        char op;if(!(cin>>op))throw runtime_error("truncated operation");
        if(op=='+'){long long l,r;cin>>l>>r;ds.insert(++nextId,l,r);}
        else if(op=='-'){int id;cin>>id;ds.erase(id);}
        else throw runtime_error("bad op");
        if(audit)ds.check();
        if(every&&(t%every==0||t+1==q))sample(t);
        cout<<ds.count()<<'\n';if(flush)cout.flush();
        ds.finish();
        if(audit)ds.check();
    }
    if(every)cerr<<"{\"sampled_payload_bytes\":"<<bytes<<",\"at\":"<<peakT<<",\"H\":"<<peakH
        <<",\"nodes\":"<<peak.nodes<<",\"physical_leaves\":"<<peak.leaves<<",\"depth\":"<<peak.depth
        <<",\"layers\":"<<peak.layers<<",\"diag_index_entries\":"<<peak.diag<<",\"tri_entries\":"<<peak.tri
        <<",\"allocated_layer_max_pairs\":"<<peak.slots<<",\"micro_word_slots\":"<<peak.wordSlots<<",\"layer_slots\":"<<peak.layerSlots<<",\"map_shells\":"<<peak.shells<<",\"angular_nodes\":"<<peak.angular<<",\"scapegoat_rebuilds\":"
        <<ds.rebuilds<<",\"rebuilt_leaf_sum\":"<<ds.rebuiltLeaves<<",\"epochs\":"<<ds.epochs
        <<",\"candidate_checks\":"<<ds.recordChecks<<",\"segment_visits\":"<<ds.segScans
        <<",\"aux_outputs\":"<<ds.sourceSlices<<",\"sizeof_node\":"<<sizeof(Node)
        <<",\"sizeof_layer\":"<<sizeof(Layer)<<",\"sizeof_map\":"<<sizeof(Tab)
        <<",\"sizeof_map_entry\":"<<sizeof(std::_Rb_tree_node<pair<const W,W>>)
        <<",\"sizeof_angular_node\":"<<sizeof(Angular::A)<<"}\n";
}
