#include <bits/stdc++.h>
#include <cassert>
#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
#endif
using namespace std;using ll=long long;const ll INF=1LL<<60;
struct I{int l,r;};
struct Op{int t,x,y;};
struct Fen{
 int n;vector<int>a;Fen(int n):n(n),a(n+1){}
 void add(int i){for(++i;i<=n;i+=i&-i)++a[i];}
 int pref(int i)const{int z=0;for(;i;i-=i&-i)z+=a[i];return z;} // count positions < i
};
struct Hist{
 struct N{int l=0,r=0,cnt=0;ll sum=0;};vector<N>v{{}};vector<int>freev;int B;
 Hist(int b):B(2*b){}
 int alloc(){if(freev.empty()){int u=v.size();v.push_back({});return u;}int u=freev.back();freev.pop_back();v[u]={};return u;}
 int add(int u,int l,int r,int x,int d){if(!u){assert(d>0);u=alloc();}
   if(l==r){v[u].cnt+=d;v[u].sum+=ll(d)*x;}else{int m=(l+r)>>1;if(x<=m)v[u].l=add(v[u].l,l,m,x,d);else v[u].r=add(v[u].r,m+1,r,x,d);v[u].cnt=v[v[u].l].cnt+v[v[u].r].cnt;v[u].sum=v[v[u].l].sum+v[v[u].r].sum;}
   if(!v[u].cnt){freev.push_back(u);return 0;}return u;
 }
 int add(int u,int x,int d){assert(x>=0&&x<=B);return add(u,0,B,x,d);}
 pair<int,ll> pref(int u,int l,int r,int x)const{if(!u||l>=x)return {};if(r<x)return {v[u].cnt,v[u].sum};int m=(l+r)>>1;auto a=pref(v[u].l,l,m,x),b=pref(v[u].r,m+1,r,x);return {a.first+b.first,a.second+b.second};}
 pair<int,ll> pref(int u,int x)const{return pref(u,0,B,x);}
 int kth(int u,int k)const{assert(k>=1&&k<=v[u].cnt);int l=0,r=B;while(l<r){int m=(l+r)>>1;int lch=v[u].l;if(v[lch].cnt>=k)u=lch,r=m;else{k-=v[lch].cnt;u=v[u].r;l=m+1;}}return l;}
};
struct Grid {
 struct N{ll sum=0;int cnt=0,mn=INT_MAX,mx=INT_MIN,tag=0;};
 int B,K,H,n;vector<I>&iv;vector<int>ps,pe,P,S,base,cell;vector<vector<int>>activeR,activeC;vector<N>v;Hist hist;Fen starts,finishes;
 Grid(vector<I>&a,int B):B(B),K((2*((int)a.size()-1)+B-1)/B),n(a.size()-1),iv(a),ps(a.size()),pe(a.size()),P(K+1),S(K+1),base(a.size()),cell(K*K),activeR(K),activeC(K),hist(B),starts(2*n),finishes(2*n){
   vector<tuple<int,int,int>> ep;ep.reserve(2*n);for(int i=1;i<=n;++i){ep.emplace_back(a[i].l,0,i);ep.emplace_back(a[i].r,1,i);}sort(ep.begin(),ep.end());
   for(int i=0;i<2*n;++i){auto [x,t,j]=ep[i];(t?pe[j]:ps[j])=i;}
   H=1;while(H<K)H<<=1;v.resize(K*2*H);
 }
 N& node(int r,int u){return v[r*2*H+u];}
 const N& node(int r,int u)const{return v[r*2*H+u];}
 void app(int r,int u,int d){auto&x=node(r,u);if(x.cnt){x.sum+=ll(d)*x.cnt;x.mn+=d;x.mx+=d;if(u<H)x.tag+=d;}}
 void push(int r,int u){auto&x=node(r,u);if(x.tag){app(r,u*2,x.tag);app(r,u*2+1,x.tag);x.tag=0;}}
 void pull(int r,int u){auto&x=node(r,u);auto&l=node(r,u*2);auto&q=node(r,u*2+1);x.cnt=l.cnt+q.cnt;x.sum=l.sum+q.sum;x.mn=min(l.mn,q.mn);x.mx=max(l.mx,q.mx);}
 void suffix(int r,int u,int l,int h,int p){if(h<p||!node(r,u).cnt)return;if(p<=l){app(r,u,1);return;}push(r,u);int m=(l+h)>>1;suffix(r,u*2,l,m,p);suffix(r,u*2+1,m+1,h,p);pull(r,u);}
 void setleaf(int r,int u,int l,int h,int c){
   if(l==h){int w=cell[r*K+c];auto &x=node(r,u);x={};x.cnt=hist.v[w].cnt;x.sum=hist.v[w].sum+ll(S[c])*x.cnt;if(x.cnt){x.mn=hist.kth(w,1)+S[c];x.mx=hist.kth(w,x.cnt)+S[c];}return;}
   push(r,u);int m=(l+h)>>1;if(c<=m)setleaf(r,u*2,l,m,c);else setleaf(r,u*2+1,m+1,h,c);pull(r,u);
 }
 void inc(int id){int r=ps[id]/B,c=pe[id]/B,&w=cell[r*K+c];w=hist.add(w,base[id],-1);++base[id];w=hist.add(w,base[id],1);setleaf(r,1,0,H-1,c);}
 int x(int i)const{return P[ps[i]/B]+S[pe[i]/B]+base[i];}
 int newscore(int i)const{return finishes.pref(ps[i])+starts.pref(pe[i])+1;}
 int degree(int i)const{return starts.pref(pe[i])-finishes.pref(ps[i])-1;}
 void insert(int i,int X){
   int rr=pe[i]/B,cc=ps[i]/B;
   for(int j=rr+1;j<=K;++j)++P[j];
   for(int id:activeR[rr])if(ps[id]>pe[i])inc(id);
   for(int c=cc+1;c<=K;++c)++S[c];
   if(cc+1<K)for(int r=0;r<K;++r)suffix(r,1,0,H-1,cc+1);
   for(int id:activeC[cc])if(pe[id]>ps[i])inc(id);
   int r=ps[i]/B,c=pe[i]/B;base[i]=X-P[r]-S[c];activeR[r].push_back(i);activeC[c].push_back(i);
   int&w=cell[r*K+c];w=hist.add(w,base[i],1);setleaf(r,1,0,H-1,c);
   starts.add(ps[i]);finishes.add(pe[i]);
 }
 pair<int,ll> rowpref(int row,int u,int l,int r,int c){if(l>=c||!node(row,u).cnt)return {};if(r<c){auto&x=node(row,u);return {x.cnt,x.sum};}push(row,u);int m=(l+r)>>1;auto a=rowpref(row,u*2,l,m,c),b=rowpref(row,u*2+1,m+1,r,c);return {a.first+b.first,a.second+b.second};}
 ll hval(int z){int W=2*z;ll ans=ll(z)*z;for(int r=0;r<K;++r){
   int j=upper_bound(S.begin()+1,S.end(),W-P[r+1])-S.begin()-1; // columns 0..j-1 low
   if(j){auto [cnt,sum]=rowpref(r,1,0,H-1,j);ans+=sum+ll(P[r]-W)*cnt;}
   for(int c=j;c<K&&P[r]+S[c]<W;++c){int w=cell[r*K+c];if(!w)continue;auto[cnt,sum]=hist.pref(w,W-P[r]-S[c]);ans+=sum+ll(P[r]+S[c]-W)*cnt;}
 }return ans;}

 pair<int,ll> below(int W){int count=0;ll sum=0;
   for(int r=0;r<K;++r){int j=upper_bound(S.begin()+1,S.end(),W-1-P[r+1])-S.begin()-1;
     if(j){auto [cnt,z]=rowpref(r,1,0,H-1,j);count+=cnt;sum+=z+ll(P[r])*cnt;}
     for(int col=j;col<K&&P[r]+S[col]<W;++col){int w=cell[r*K+col];if(!w)continue;auto [cnt,z]=hist.pref(w,W-P[r]-S[col]);count+=cnt;sum+=z+ll(P[r]+S[col])*cnt;}
   }return {count,sum};
 }
 void reportCell(int r,int c,int L,int R,vector<int>&out)const{
   int w=cell[r*K+c];if(!w)return;int off=P[r]+S[c];int lo=hist.pref(w,L-off).first,hi=hist.pref(w,R+1-off).first;
   for(int k=lo+1;k<=hi;++k)out.push_back(hist.kth(w,k)+off);
 }
 void reportFull(int r,int u,int l,int h,int L,int R,int A,int B,vector<int>&out)const{
   if(h<L||l>R||!node(r,u).cnt)return;
   if(l==h){reportCell(r,l,A,B,out);return;}
   int m=(l+h)>>1;reportFull(r,u*2,l,m,L,R,A,B,out);reportFull(r,u*2+1,m+1,h,L,R,A,B,out);
 }
 vector<int> reportBand(int A,int B,int reserveCnt)const{
   vector<int>out;out.reserve(reserveCnt);
   for(int r=0;r<K;++r){
     int l=lower_bound(S.begin(),S.begin()+K,A-P[r])-S.begin();
     int h=upper_bound(S.begin()+1,S.end(),B-P[r+1])-S.begin()-1;
     if(l<h)reportFull(r,1,0,H-1,l,h-1,A,B,out);
     for(int W:{A,B+1}){
       int j=upper_bound(S.begin()+1,S.end(),W-1-P[r+1])-S.begin()-1;
       for(int col=j;col<K&&P[r]+S[col]<W;++col){
         if(W!=A&&P[r]+S[col]<A&&P[r+1]+S[col+1]>=A)continue;
         reportCell(r,col,A,B,out);
       }
     }
   }assert((int)out.size()==reserveCnt);return out;
 }

 struct E{int key,r,u,k;bool operator<(const E&x)const{return key>x.key;}};
 void collect(int r,int u,int l,int h,int L,int R,int sign,priority_queue<E>&pq){
   auto&z=node(r,u);if(h<L||l>R||!z.cnt)return;
   if(L<=l&&h<=R){pq.push({sign*((sign==1?z.mn:z.mx)+P[r]),r,u,0});return;}
   push(r,u);int m=(l+h)>>1;collect(r,u*2,l,m,L,R,sign,pq);collect(r,u*2+1,m+1,h,L,R,sign,pq);
 }
 vector<int> top(int T,bool finishAxis,bool suffixDir,int pos,int sign){
   priority_queue<E> pq;int k=pos/B;
   if(finishAxis){
     int l=suffixDir?k+1:0,r=suffixDir?K-1:k-1;
     if(l<=r)for(int i=0;i<K;++i)collect(i,1,0,H-1,l,r,sign,pq);
     for(int j:activeC[k])if(suffixDir?pe[j]>pos:pe[j]<pos)pq.push({sign*x(j),-1,0,0});
   }else{
     int l=suffixDir?k+1:0,r=suffixDir?K-1:k-1;
     if(l<=r)for(int i=l;i<=r;++i)collect(i,1,0,H-1,0,K-1,sign,pq);
     for(int j:activeR[k])if(suffixDir?ps[j]>pos:ps[j]<pos)pq.push({sign*x(j),-1,0,0});
   }
   vector<int>res;res.reserve(T);
   while(!pq.empty()&&(int)res.size()<T){E item=pq.top();pq.pop();int key=item.key,r=item.r,u=item.u,k=item.k;if(r<0){res.push_back(sign*key);continue;}
     auto getkey=[&](int u){auto&z=node(r,u);return sign*((sign==1?z.mn:z.mx)+P[r]);};
     // A popped canonical node emits one occurrence directly; defer sibling.
     while(u<H){push(r,u);int a=u*2,b=u*2+1;if(!node(r,a).cnt)swap(a,b);else if(node(r,b).cnt&&getkey(a)>getkey(b))swap(a,b);if(node(r,b).cnt)pq.push({getkey(b),r,b,0});u=a;}
     int c=u-H,w=cell[r*K+c],cnt=hist.v[w].cnt;
     if(!k)k=sign==1?1:cnt;
     int value=hist.kth(w,k)+P[r]+S[c];res.push_back(value);k+=sign;
     if(k>=1&&k<=cnt)pq.push({sign*(hist.kth(w,k)+P[r]+S[c]),r,u,k});
   }
   return res;
 }
};
struct Seq{
 struct N{int l=0,r=0,h=1,sz=1;array<ll,3>v{};array<int,3>arg{};ll lazy=0;};
 vector<N>a{{}};int root;static constexpr int C[3]={-2,0,2};
 Seq(int n){a.reserve(2*n+4);a[0].h=a[0].sz=0;root=leaf(0);}
 int leaf(ll x){N z;z.v.fill(x);int u=a.size();a.push_back(z);return u;}
 void app(int u,ll d){auto&z=a[u];for(ll&x:z.v)x+=d;if(z.l)z.lazy+=d;}
 void push(int u){auto&x=a[u];if(x.lazy){app(x.l,x.lazy);app(x.r,x.lazy);x.lazy=0;}}
 void pull(int u){auto&z=a[u];auto&x=a[z.l];auto&y=a[z.r];z.h=max(x.h,y.h)+1;z.sz=x.sz+y.sz;for(int c=0;c<3;++c){ll R=y.v[c]+ll(C[c])*x.sz;if(x.v[c]<=R)z.v[c]=x.v[c],z.arg[c]=x.arg[c];else z.v[c]=R,z.arg[c]=x.sz+y.arg[c];}}
 int parent(int l,int r){N z;z.l=l;z.r=r;int u=a.size();a.push_back(z);pull(u);return u;}
 int rotL(int u){push(u);int w=a[u].r;push(w);a[u].r=a[w].l;a[w].l=u;pull(u);pull(w);return w;}
 int rotR(int u){push(u);int w=a[u].l;push(w);a[u].l=a[w].r;a[w].r=u;pull(u);pull(w);return w;}
 int bal(int u){int l=a[u].l,r=a[u].r;int d=a[l].h-a[r].h;if(d>1){push(l);if(a[a[l].l].h<a[a[l].r].h)a[u].l=rotL(l);return rotR(u);}if(d< -1){push(r);if(a[a[r].r].h<a[a[r].l].h)a[u].r=rotR(r);return rotL(u);}pull(u);return u;}
 int ins(int u,int p,ll x){if(!a[u].l){int w=leaf(x);return p?parent(u,w):parent(w,u);}push(u);int k=a[a[u].l].sz;if(p<k)a[u].l=ins(a[u].l,p,x);else a[u].r=ins(a[u].r,p-k,x);return bal(u);}
 ll get(int u,int p){while(a[u].l){push(u);int l=a[u].l;if(p<a[l].sz)u=l;else p-=a[l].sz,u=a[u].r;}return a[u].v[1];}
 void dup(int p){ll x=get(root,p);root=ins(root,p+1,x);}
 void add(int u,int l,int r,ll d){if(l>r||r<0||l>=a[u].sz)return;if(l<=0&&r>=a[u].sz-1){app(u,d);return;}push(u);int k=a[a[u].l].sz;add(a[u].l,l,r,d);add(a[u].r,l-k,r-k,d);pull(u);}
 void add(int l,int r,ll d){if(l<=r)add(root,l,r,d);}
 pair<ll,int> query(int u,int p,int l,int r,int c){if(l>r||p>r||p+a[u].sz-1<l)return {INF,-1};if(l<=p&&p+a[u].sz-1<=r)return {a[u].v[c]+ll(C[c])*p,p+a[u].arg[c]};push(u);int k=a[a[u].l].sz;return min(query(a[u].l,p,l,r,c),query(a[u].r,p+k,l,r,c));}
 pair<ll,int> query(int l,int r,int c){return l>r?make_pair(INF,-1):query(root,0,l,r,c);}
};

struct Blocks {
 struct N{int l=0,r=0,h=1,len=1,sum=1,flag=0;bool tag=false;};vector<N>a{{}};int root,W;ll splits=0;
 Blocks(int n,int W):W(W){a.reserve(2*n/W+16);a[0].h=a[0].sum=a[0].len=0;root=leaf(1,0);}
 int leaf(int len,int flag){N z;z.len=z.sum=len;z.flag=flag;int u=a.size();a.push_back(z);return u;}
 void full(int u){if(a[u].l)a[u].tag=true;else a[u].flag=2;}
 void push(int u){if(a[u].tag){full(a[u].l);full(a[u].r);a[u].tag=false;}}
 void pull(int u){auto&z=a[u];z.sum=a[z.l].sum+a[z.r].sum;z.h=1+max(a[z.l].h,a[z.r].h);}
 int rotL(int u){push(u);int w=a[u].r;push(w);a[u].r=a[w].l;a[w].l=u;pull(u);pull(w);return w;}
 int rotR(int u){push(u);int w=a[u].l;push(w);a[u].l=a[w].r;a[w].r=u;pull(u);pull(w);return w;}
 int bal(int u){int l=a[u].l,r=a[u].r;int d=a[l].h-a[r].h;if(d>1){push(l);if(a[a[l].l].h<a[a[l].r].h)a[u].l=rotL(l);return rotR(u);}if(d< -1){push(r);if(a[a[r].r].h<a[a[r].l].h)a[u].r=rotR(r);return rotL(u);}pull(u);return u;}
 int dup(int u,int i){if(!a[u].l){int k=++a[u].len;a[u].sum=k;if(k<=2*W)return u;int flag=a[u].flag;int l=leaf(k/2,flag),r=leaf(k-k/2,flag);a[u].l=l;a[u].r=r;++splits;pull(u);return u;}
   push(u);int k=a[a[u].l].sum;if(i<k)a[u].l=dup(a[u].l,i);else a[u].r=dup(a[u].r,i-k);return bal(u);
 }
 void dup(int i){root=dup(root,i);}
 void mark(int u,int p,int l,int r){if(l>r||p>r||p+a[u].sum-1<l)return;if(l<=p&&p+a[u].sum-1<=r){full(u);return;}
   if(!a[u].l){a[u].flag=max(a[u].flag,1);return;}push(u);mark(a[u].l,p,l,r);mark(a[u].r,p+a[a[u].l].sum,l,r);
 }
 void mark(int l,int r){if(l<=r)mark(root,0,l,r);}
 struct Info{int u,l,r,flag;};
 Info get(int i){int u=root,p=0;while(a[u].l){push(u);int k=a[a[u].l].sum;if(i<p+k)u=a[u].l;else p+=k,u=a[u].r;}return {u,p,p+a[u].len-1,a[u].flag};}
 void clean(int u){assert(!a[u].l);a[u].flag=0;}
};

struct Solver{
 Grid g;Seq s;Blocks blocks;int n=0,T,W,N;ll evaluations=0,corrections=0,fullRefresh=0,partialRefresh=0,highBlocks=0;
 Solver(vector<I>&a,int b,int t,int w):g(a,b),s(a.size()+1),blocks(a.size()+1,w),T(t),W(w),N(a.size()-1){}
 void insert(int i){
   int X=g.newscore(i),k=X/2;
   auto l=g.top(T,true,true,g.ps[i],1);for(int&x:l)++x;sort(l.begin(),l.end());
   auto r=g.top(T,false,false,g.pe[i],-1);for(int&x:r)++x;sort(r.rbegin(),r.rend());
   s.dup(k);blocks.dup(k);++n;
   int lstop=k,rstart=k+1;if((int)l.size()>=T){lstop=min(lstop,(l[T-1]-1)/2);l.resize(T);}if((int)r.size()>=T){rstart=max(rstart,r[T-1]/2+1);r.resize(T);}
   for(int j=0;j<(int)l.size();){int t=j+1,z=(l[j]+1)/2;while(t<(int)l.size()&&(l[t]+1)/2==z)++t;s.add(z,lstop,t-j);j=t;}
   for(int j=0;j<(int)r.size();){int t=j+1,z=r[j]/2;while(t<(int)r.size()&&r[t]/2==z)++t;s.add(rstart,z,t-j);j=t;}
   blocks.mark(lstop+1,k);blocks.mark(k+1,rstart-1);g.insert(i,X);
 }
 void refresh(Blocks::Info b){
   ++evaluations;if(b.flag==2)++fullRefresh;else ++partialRefresh;int l=b.l,r=b.r;
   auto [cnt,su]=g.below(2*l);auto [c2,s2]=g.below(2*r+1);int count=c2-cnt,d=4*W,cap=2*d+(2*N)/d;
   if(count>cap){++highBlocks;for(int z=l;z<=r;++z){ll old=s.get(s.root,z);if(old<N)s.add(z,z,N-old),++corrections;}blocks.clean(b.u);return;}
   auto xs=g.reportBand(2*l,2*r,count);sort(xs.begin(),xs.end());ll h=ll(l)*l+su-2LL*l*cnt;int j=0;
   for(int z=l;z<=r;++z){ll old=s.get(s.root,z);assert(h>=old);if(h>old)s.add(z,z,h-old),++corrections;
     while(j<(int)xs.size()&&xs[j]<=2*z)++j,++cnt;int odd=0;while(j<(int)xs.size()&&xs[j]==2*z+1)++j,++odd;
     h+=2LL*z+1-2LL*cnt-odd;cnt+=odd;
   }
   blocks.clean(b.u);
 }
 ll query(int i,int j){int a=g.x(i),b=g.x(j);if(a>b)swap(a,b);int D=min(g.degree(i),g.degree(j));if(!D)return 0;
   for(;;){auto A=s.query(0,(a-1)/2,0),B=s.query((a+1)/2,b/2,1),C=s.query(b/2+1,n,2);A.first+=a;C.first-=b;auto [v,z]=min({A,B,C});if(v>=D)return D;
     auto binfo=blocks.get(z);if(!binfo.flag)return v;refresh(binfo);
   }
 }
};
ll brute(const vector<I>&a,int n,int s,int t){ll z=INF;for(int m=0;m<(1<<n);++m)if((m>>(s-1)&1)&&!(m>>(t-1)&1)){int q=0;for(int i=1;i<=n;++i)for(int j=1;j<i;++j)if(max(a[i].l,a[j].l)<=min(a[i].r,a[j].r)&&((m>>(i-1)&1)!=(m>>(j-1)&1)))++q;z=min(z,ll(q));}return z;}
ll staticQuery(const vector<I>&a,int n,int s,int t){vector<int>x(n+1),d(n+1);for(int i=1;i<=n;++i){int p=0,R=0;for(int j=1;j<=n;++j){p+=a[j].r<a[i].l;R+=a[j].l<=a[i].r;}x[i]=p+R;d[i]=R-p-1;}
 ll ans=min(d[s],d[t]);int l=min(x[s],x[t]),r=max(x[s],x[t]);for(int z=0;z<=n;++z){ll h=ll(z)*z;for(int i=1;i<=n;++i)h+=min(0,x[i]-2*z);ans=min(ans,h+max({0,l-2*z,2*z-r}));}return ans;}
void verify(){
 mt19937_64 rng(71129);ll cnt=0,points=0;
 for(int t=0;t<1600;++t){int n=2+rng()%10;vector<I>a(n+1);for(int i=1;i<=n;++i){int l=rng()%11,r=rng()%11;if(l>r)swap(l,r);a[i]={l,r};}
   int B=1+rng()%(2*n+1),T=1+rng()%n;Solver s(a,B,T,1+rng()%n);
   for(int i=1;i<=n;++i){s.insert(i);
     vector<int>x(i+1);for(int j=1;j<=i;++j){int p=0,R=0;for(int k=1;k<=i;++k){p+=a[k].r<a[j].l;R+=a[k].l<=a[j].r;}x[j]=p+R;if(x[j]!=s.g.x(j)||R-p-1!=s.g.degree(j)){cerr<<"SCORE FAIL"<<endl;exit(1);}}
     for(int z=0;z<=i;++z){ll h=ll(z)*z;for(int j=1;j<=i;++j)h+=min(0,x[j]-2*z);ll v=s.g.hval(z),L=s.s.get(s.s.root,z);auto ib=s.blocks.get(z);if(h!=v||h<L||(!ib.flag&&L<n&&h!=L)||(ib.flag==2&&h-L<T)){cerr<<"H FAIL "<<t<<" "<<i<<" "<<z<<" "<<h<<" "<<v<<" "<<L<<" T "<<T<<endl;exit(2);}++points;}
     for(int k=0;k<4&&i>=2;++k){int u=1+rng()%i,v=1+rng()%(i-1);if(v>=u)++v;ll p=s.query(u,v),q=brute(a,i,u,v);if(p!=q){cerr<<"QUERY FAIL "<<t<<" "<<i<<" "<<p<<" "<<q<<endl;exit(3);}++cnt;}
   }
 }
 cout<<"PASS "<<points<<" exact score/h/lower-bound invariants; "<<cnt<<" original cut enumerations\n";
}
double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
double rss(){
#ifdef _WIN32
 PROCESS_MEMORY_COUNTERS c;if(GetProcessMemoryInfo(GetCurrentProcess(),&c,sizeof(c)))return c.PeakWorkingSetSize/1048576.0;
#endif
 return 0;
}
void bench(int n,int B,int T,int seed,string mode){
 mt19937_64 g(seed);vector<I>a(n+1);for(int i=1;i<=n;++i){int l=g()%(4*n+1),r=g()%(4*n+1);if(mode=="two-clique"){if(i<=n/2){if(i&1)l=0,r=1;else l=10,r=11;}else l=0,r=11;}else if(mode=="gadget"){int j=(i-1)%5,off=20*((i-1)/5);int L[5]={10,5,2,10,12},R[5]={13,11,7,11,14};l=off+L[j];r=off+R[j];}else if(mode=="unit")r=l+max(1,n/10);else if(mode=="nested")l=i,r=2*n-i;else if(mode=="ties")l%=20,r%=20;if(l>r)swap(l,r);a[i]={l,r};}
 vector<pair<int,int>>qs(n+1);for(int i=2;i<=n;++i){int s=1+g()%i,t=1+g()%(i-1);if(t>=s)++t;if(mode=="two-clique")s=1,t=2;else if(mode=="gadget"&&i>=5){s=((i-5)/5)*5+1;t=s+1;}qs[i]={s,t};}
 double st=now();Solver s(a,B,T,B);double build=now()-st;unsigned long long hash=0;st=now();for(int i=1;i<=n;++i){s.insert(i);if(i>=2){auto[u,v]=qs[i];ll z=s.query(u,v);if(mode=="two-clique"&&z!=(i<=n/2?0:(min((n/2+1)/2,n/4)-1+i-n/2))){cerr<<"TWO CLIQUE FAIL "<<i<<" "<<z<<endl;exit(7);}if(n<=300&&z!=staticQuery(a,i,u,v)){cerr<<"BENCH FAIL"<<endl;exit(4);}hash=hash*13331+z;}}
 cout<<fixed<<setprecision(6)<<mode<<","<<n<<","<<B<<","<<T<<","<<seed<<","<<build<<","<<now()-st<<","<<rss()<<","<<s.evaluations<<","<<s.corrections<<","<<s.fullRefresh<<","<<s.partialRefresh<<","<<s.highBlocks<<","<<s.blocks.splits<<","<<hash<<endl;
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 if(argc>1&&string(argv[1])=="verify"){verify();return 0;}
 if(argc>1&&string(argv[1])=="bench"){bench(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),atoi(argv[5]),argv[6]);return 0;}
 int q;cin>>q;vector<I>a(1);vector<Op>o(q);for(auto&x:o){cin>>x.t;if(x.t==1){int l,r;cin>>l>>r;a.push_back({l,r});x.x=a.size()-1;}else cin>>x.x>>x.y;}
 int n=a.size()-1;if(!n)return 0;int B=max(1,int(ceil(sqrt(n+1.0)))),T=B;if(argc>=3)B=atoi(argv[1]),T=atoi(argv[2]);Solver s(a,B,T,B);
 for(auto x:o)if(x.t==1)s.insert(x.x);else cout<<s.query(x.x,x.y)<<'\n';
}
