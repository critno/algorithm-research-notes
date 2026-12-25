
#include <bits/stdc++.h>
#include <cassert>
using namespace std;
using U=uint64_t;
using W=__uint128_t;
static const U M=(1ULL<<61)-1;
U mul(U a,U b){W c=W(a)*b; U d=(U(c)&M)+(U)(c>>61); return d>=M?d-M:d;}
U add(U a,U b){U c=a+b; return c>=M?c-M:c;}
U base;
vector<U> pw{1},geo{0};
void ensure(int n){while((int)pw.size()<=n){pw.push_back(mul(pw.back(),base));geo.push_back(add(mul(geo.back(),base),1));}}
U cat(U a,U b,int nb){return add(mul(a,pw[nb]),b);}
const int ALPHA=26;

struct F;
using FP=shared_ptr<const F>;
struct F{
    FP a,b; int h=1,k=1,n=0,cnt=0,maxl=0,maxoff=0,len=0,p=0;
};
int fh(FP x){return x?x->h:0;}
int fn(FP x){return x?x->n:0;}
int fk(FP x){return x?x->k:0;}
FP fleaf(int len,int p=1){auto x=make_shared<F>(); x->len=len;x->p=p;x->n=len*p;x->cnt=p;x->maxl=len;return x;}
FP fnode(FP a,FP b){if(!a)return b;if(!b)return a;auto x=make_shared<F>();
    x->a=a;x->b=b;x->h=1+max(fh(a),fh(b));x->k=fk(a)+fk(b);x->n=fn(a)+fn(b);x->cnt=a->cnt+b->cnt;
    if(a->maxl>=b->maxl){x->maxl=a->maxl;x->maxoff=a->maxoff;}else{x->maxl=b->maxl;x->maxoff=a->n+b->maxoff;} return x;}
FP fbal(FP a,FP b){
    if(fh(a)>fh(b)+1){auto l=a->a,r=a->b;if(fh(l)>=fh(r))return fnode(l,fnode(r,b));return fnode(fnode(l,r->a),fnode(r->b,b));}
    if(fh(b)>fh(a)+1){auto l=b->a,r=b->b;if(fh(r)>=fh(l))return fnode(fnode(a,l),r);return fnode(fnode(a,l->a),fnode(l->b,r));}
    return fnode(a,b);
}
FP fjoin(FP a,FP b){if(!a)return b;if(!b)return a;
    if(fh(a)>fh(b)+1)return fbal(a->a,fjoin(a->b,b));
    if(fh(b)>fh(a)+1)return fbal(fjoin(a,b->a),b->b);
    return fnode(a,b);}
pair<FP,FP> fsplit(FP x,int k){if(!x||!k)return {nullptr,x};if(k==x->k)return {x,nullptr};
    if(k<=fk(x->a)){auto [a,b]=fsplit(x->a,k);return {a,fjoin(b,x->b)};}
    auto [a,b]=fsplit(x->b,k-fk(x->a));return {fjoin(x->a,a),b};}
struct Sel{int off,len,p;};
Sel fsel(FP x,int k){int off=0;while(x->a){if(k<fk(x->a))x=x->a;else{k-=fk(x->a);off+=fn(x->a);x=x->b;}}return {off,x->len,x->p};}
int foff(FP x,int k){return k==fk(x)?fn(x):fsel(x,k).off;}

struct R; using RP=shared_ptr<const R>;
struct R{
    RP a,b; int n=1,h=1,uni=0,tag=0; // uni 1..ALPHA if uniform; tag bits: rev 1, inversion 2.
    array<U,4> hash{};array<FP,4> lf{};
};
int rn(RP x){return x?x->n:0;}
int rh(RP x){return x?x->h:0;}
int inv(int c){return ALPHA+1-c;}
RP assign(RP x,int c){if(!x||x->uni==c)return x;auto y=make_shared<R>(*x);y->uni=c;y->tag=0;FP f=fleaf(1,x->n);
    for(int v=0;v<4;v++){y->hash[v]=mul((v&2)?inv(c):c,geo[x->n]);y->lf[v]=f;}return y;}
RP rleaf(int c){ensure(1);auto x=make_shared<R>();x->uni=c;FP f=fleaf(1);for(int v=0;v<4;v++){x->hash[v]=(v&2)?inv(c):c;x->lf[v]=f;}return x;}
RP flip(RP x,int v){if(!x||!v)return x;if(x->uni)return (v&2)?assign(x,inv(x->uni)):x;
    auto y=make_shared<R>(*x);y->tag^=v;for(int j=0;j<4;j++){y->hash[j]=x->hash[j^v];y->lf[j]=x->lf[j^v];}return y;}
pair<RP,RP> kids(RP x){assert(x->a);if(x->uni)return {assign(x->a,x->uni),assign(x->b,x->uni)};
    if(x->tag&1)return {flip(x->b,x->tag),flip(x->a,x->tag)};
    return {flip(x->a,x->tag),flip(x->b,x->tag)};
}
U hashpart(const R* x,int v,int l,int n){if(!n)return 0;if(l==0&&n==x->n)return x->hash[v];
    if(x->uni)return mul((v&2)?inv(x->uni):x->uni,geo[n]);
    v^=x->tag;const R* a=(v&1)?x->b.get():x->a.get(),*b=(v&1)?x->a.get():x->b.get();int na=a->n;
    if(l>=na)return hashpart(b,v,l-na,n);if(l+n<=na)return hashpart(a,v,l,n);
    int k=na-l;return cat(hashpart(a,v,l,k),hashpart(b,v,0,n-k),n-k);
}
int at(const R*x,int v,int i){if(x->uni)return (v&2)?inv(x->uni):x->uni;v^=x->tag;const R* a=(v&1)?x->b.get():x->a.get(),*b=(v&1)?x->a.get():x->b.get();return i<a->n?at(a,v,i):at(b,v,i-a->n);}
int cmp(const R*x,int v,int a,int na,int b,int nb){if(a==b)return (na>nb)-(na<nb);int l=0,r=min(na,nb)+1;while(l+1<r){int m=(l+r)/2;if(hashpart(x,v,a,m)==hashpart(x,v,b,m))l=m;else r=m;}
    if(l==min(na,nb))return (na>nb)-(na<nb);return at(x,v,a+l)-at(x,v,b+l);
}
FP mergeLF(const R*x,int v,FP U,FP V){if(!U)return V;if(!V)return U;
    int n=fn(U),m=fk(U),k=fk(V),N=fn(U)+fn(V);
    auto u=fsel(U,m-1),w=fsel(V,0);int c=cmp(x,v,u.off,u.len,n,w.len);
    if(c>0)return fjoin(U,V);
    if(c==0){auto [L,_]=fsplit(U,m-1);auto [__,R]=fsplit(V,1);return fjoin(fjoin(L,fleaf(u.len,u.p+w.p)),R);}
    int a=0,b=m-1;
    while(a<b){int mid=(a+b)/2,p=foff(U,mid),q=foff(U,mid+1);if(cmp(x,v,p,N-p,q,N-q)<0)b=mid;else a=mid+1;}
    int i=a,z=foff(U,i);a=0;b=k;
    while(a<b){int mid=(a+b)/2,p=n+foff(V,mid);if(cmp(x,v,p,N-p,z,N-z)<0)b=mid;else a=mid+1;}
    int j=a,end=n+foff(V,j),len=end-z,p=1;assert(len>0);
    auto [L,_]=fsplit(U,i);auto [__,R]=fsplit(V,j);
    if(L){auto q=fsel(L,L->k-1);if(q.len==len&&cmp(x,v,q.off,len,z,len)==0){p+=q.p;L=fsplit(L,L->k-1).first;}}
    if(R){auto q=fsel(R,0);if(q.len==len&&cmp(x,v,end,len,z,len)==0){p+=q.p;R=fsplit(R,1).second;}}
    return fjoin(fjoin(L,fleaf(len,p)),R);
}
RP rnode(RP a,RP b){if(!a)return b;if(!b)return a;auto x=make_shared<R>();x->a=a;x->b=b;x->n=a->n+b->n;x->h=1+max(a->h,b->h);ensure(x->n);
    if(a->uni&&a->uni==b->uni){x->uni=a->uni;FP f=fleaf(1,x->n);for(int v=0;v<4;v++){x->hash[v]=mul((v&2)?inv(x->uni):x->uni,geo[x->n]);x->lf[v]=f;}return x;}
    for(int v=0;v<4;v++){RP l=(v&1)?b:a,r=(v&1)?a:b;x->hash[v]=cat(l->hash[v],r->hash[v],r->n);}
    for(int v=0;v<4;v++){RP l=(v&1)?b:a,r=(v&1)?a:b;x->lf[v]=mergeLF(x.get(),v,l->lf[v],r->lf[v]);}return x;
}
RP rbal(RP a,RP b){if(rh(a)>rh(b)+1){auto [l,r]=kids(a);if(rh(l)>=rh(r))return rnode(l,rnode(r,b));auto [x,y]=kids(r);return rnode(rnode(l,x),rnode(y,b));}
    if(rh(b)>rh(a)+1){auto [l,r]=kids(b);if(rh(r)>=rh(l))return rnode(rnode(a,l),r);auto [x,y]=kids(l);return rnode(rnode(a,x),rnode(y,r));}
    return rnode(a,b);}
RP rjoin(RP a,RP b){if(!a)return b;if(!b)return a;if(rh(a)>rh(b)+1){auto[l,r]=kids(a);return rbal(l,rjoin(r,b));}
    if(rh(b)>rh(a)+1){auto[l,r]=kids(b);return rbal(rjoin(a,l),r);}return rnode(a,b);}
pair<RP,RP> rsplit(RP x,int k){if(!x||!k)return {nullptr,x};if(k==x->n)return {x,nullptr};auto [a,b]=kids(x);
    if(k<=a->n){auto[l,r]=rsplit(a,k);return {l,rjoin(r,b)};}auto[l,r]=rsplit(b,k-a->n);return {rjoin(a,l),r};}
RP build(const string&s,int l,int r){if(l==r)return nullptr;if(r-l==1)return rleaf(s[l]-'a'+1);int m=(l+r)/2;return rnode(build(s,l,m),build(s,m,r));}
RP rslice(RP x,int l,int r){return rsplit(rsplit(x,r).first,l).second;}
RP replace(RP x,int l,int r,RP y){auto [a,b]=rsplit(x,l);auto [_,c]=rsplit(b,r-l);return rjoin(rjoin(a,y),c);}
RP modify(RP x,int l,int r,int op,int c=0){auto[a,b]=rsplit(x,l);auto[y,z]=rsplit(b,r-l);y=op==4?assign(y,c):flip(y,op);return rjoin(rjoin(a,y),z);}
string materialize(RP x,int v=0){string s;for(int i=0;i<rn(x);i++)s.push_back('a'+at(x.get(),v,i)-1);return s;}
vector<pair<int,int>> materializeF(FP x){vector<pair<int,int>> f;for(int i=0;i<fk(x);i++){auto q=fsel(x,i);f.emplace_back(q.len,q.p);}return f;}
vector<pair<int,int>> duval(const string&s){vector<pair<int,int>> f;for(int i=0;i<(int)s.size();){int j=i+1,k=i;while(j<(int)s.size()&&s[k]<=s[j]){if(s[k]<s[j])k=i;else++k;++j;}int p=j-k;string w=s.substr(i,p);int cnt=0;while(i<=k)i+=p,++cnt;f.emplace_back(p,cnt);}
    // Duval typically groups runs itself; coalesce equal actual consecutive base words unconditionally.
    vector<pair<int,int>> g;int off=0,prev=0;for(auto [len,p]:f){if(!g.empty()&&g.back().first==len&&s.compare(prev,len,s,off,len)==0)g.back().second+=p;else{g.emplace_back(len,p);prev=off;}off+=len*p;}return g;}
int main(int argc,char**argv){
    uint64_t seed=123456789;mt19937_64 rng(seed);base=1000003+rng()%(M-2000006); // reproducible test; use secret random seed in real deployment.
    int trials=argc>1?atoi(argv[1]):5000;RP root;string s;auto rnd=[&](int n){return rng()%n;};int checks=0;
    for(int t=0;t<trials;t++){
        int n=s.size(),op=n?rnd(8):0;
        if(n>180)op=1;
        if(op==0){int i=rnd(n+1);char c='a'+rnd(6);s.insert(s.begin()+i,c);root=replace(root,i,i,rleaf(c-'a'+1));}
        else if(op==1){int i=rnd(n);s.erase(s.begin()+i);root=replace(root,i,i+1,nullptr);}
        else if(op==2){int i=rnd(n);char c='a'+rnd(6);s[i]=c;root=replace(root,i,i+1,rleaf(c-'a'+1));}
        else {int l=rnd(n),r=l+1+rnd(n-l);if(op==3){reverse(s.begin()+l,s.begin()+r);root=modify(root,l,r,1);}
              if(op==4){for(int j=l;j<r;j++)s[j]='z'-(s[j]-'a');root=modify(root,l,r,2);}
              if(op==5){char c='a'+rnd(6);fill(s.begin()+l,s.begin()+r,c);root=modify(root,l,r,4,c-'a'+1);}
              if(op==6){string sub=s.substr(l,r-l);auto q=rslice(root,l,r);int pos=rnd(n+1);s.insert(pos,sub);root=replace(root,pos,pos,q);}
              if(op==7){string sub=s.substr(l,r-l);auto q=rslice(root,l,r);s.erase(l,r-l);root=replace(root,l,r,nullptr);int pos=rnd(s.size()+1);s.insert(pos,sub);root=replace(root,pos,pos,q);}
        }
        if(root){assert(materialize(root)==s);for(int v=0;v<4;v++){string w=s;if(v&1)reverse(w.begin(),w.end());if(v&2)for(char&c:w)c='z'-(c-'a');auto a=materializeF(root->lf[v]),b=duval(w);if(a!=b){cerr<<"FAIL "<<t<<" "<<v<<" "<<w<<"\n";return 1;}++checks;}
          for(int z=0;z<3;z++){int l=rnd(s.size()),r=l+1+rnd(s.size()-l);RP q=rslice(root,l,r);string w=s.substr(l,r-l);assert(materialize(q)==w);if(materializeF(q->lf[0])!=duval(w)){cerr<<"QUERY FAIL\n";return 1;}++checks;}
        }else assert(s.empty());
    }
    cout<<"PASS "<<trials<<" random edits; "<<checks<<" LF comparisons to Duval\n";
}



