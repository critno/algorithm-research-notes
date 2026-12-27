// Experimental single-history synchronizing macro parser.
// Not the theoretical ensemble algorithm; tau/K/frequency are practical settings.
// Exact token equality, exact rational greedy ranking, ordinary SLP reconstruction.
#include <bits/stdc++.h>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#endif
using namespace std;
using I = __int128_t;
struct VH{
 size_t operator()(vector<int> const&a) const {
  uint64_t h=0x9e3779b97f4a7c15ULL;
  for(int x:a){h^=uint64_t(x)+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);}
  return h;
 }
};
struct Grammar{
 vector<vector<int>> r;
 long long cost=0;
 explicit Grammar(int sig):r(sig){}
 int add(vector<int> v){
  if(v.empty())throw runtime_error("empty rule");
  if(v.size()==1)return v[0];
  cost+=v.size();int h=r.size();r.push_back(move(v));return h;
 }
 int pow(int b,int k){
  if(k<=0)throw runtime_error("nonpositive");
  int h=-1;
  while(k){if(k&1)h=(h<0?b:add({h,b}));k>>=1;if(k)b=add({b,b});}
  return h;
 }
 int compileGap(vector<int>const& dbl,int d){
  int L=32-__builtin_clz((unsigned)d),b=max(1,(31-__builtin_clz((unsigned)L))/2);
  vector<vector<int>> buckets(1<<b);
  for(int j=0;d; j+=b,d>>=b){int v=d&((1<<b)-1);if(v)buckets[v].push_back(dbl[j]);}
  vector<int> all;
  for(int v=1;v<(1<<b);v++)if(!buckets[v].empty())all.push_back(pow(add(move(buckets[v])),v));
  return add(move(all));
 }
 long long reachable(int root)const{
  vector<char>vis(r.size());
  vector<int>q={root};long long val=0;
  while(!q.empty()){int x=q.back();q.pop_back();if(vis[x])continue;vis[x]=1;val+=r[x].size();for(int y:r[x])q.push_back(y);}
  return val;
 }
 bool check(int root,vector<int> const& orig)const{
  vector<int>q={root};size_t i=0;
  while(!q.empty()){int x=q.back();q.pop_back();if(r[x].empty()){if(i>=orig.size()||orig[i++]!=x)return false;}else for(auto it=r[x].rbegin();it!=r[x].rend();++it)q.push_back(*it);}
  return i==orig.size();
 }
};
struct VecIntern{
 unordered_map<vector<int>,int,VH> id;
 vector<vector<int>> val;
 int get(vector<int> v){auto it=id.find(v);if(it!=id.end())return it->second;int k=val.size();val.push_back(v);id.emplace(move(v),k);return k;}
};
bool period(vector<int> const&w,int l,int r,int p){
 for(int i=l+p;i<r;i++)if(w[i]!=w[i-p])return false;
 return true;
}
int smallper(vector<int>const&w,int l,int r,int bound){
 for(int p=1;p<=bound;p++)if(period(w,l,r,p))return p;
 return -1;
}
struct Copy{int l,r,a;};
struct Win{int pos,ctx,e1,e2;I base,unit;bool done=false;};
// Exact equality rank compression using stable integer pair sorting.
// IDs are remapped to first occurrence so boundary-class order stays stable.
vector<int> pairRanks(vector<int>const&a,int shift,int count){
 vector<int>idx(count),tmp(count),out(count);iota(idx.begin(),idx.end(),0);
 int mx=*max_element(a.begin(),a.end());vector<int>cnt(mx+1);
 auto radix=[&](int d){
  fill(cnt.begin(),cnt.end(),0);for(int i:idx)cnt[a[i+d]]++;
  int p=0;for(int&x:cnt){int y=x;x=p;p+=y;}
  for(int i:idx)tmp[cnt[a[i+d]]++]=i;idx.swap(tmp);
 };
 radix(shift);radix(0);int q=0;
 for(int j=0;j<count;j++){if(j&&(a[idx[j]]!=a[idx[j-1]]||a[idx[j]+shift]!=a[idx[j-1]+shift]))q++;out[idx[j]]=q;}
 vector<int>remap(q+1,-1);int next=0;
 for(int&x:out){if(remap[x]<0)remap[x]=next++;x=remap[x];}
 return out;
}
pair<vector<int>,vector<int>> gramContextRanks(vector<int>const&w,int tau){
 int m=w.size();vector<int>cur=w,a,ctx;
 // First-occurrence dense symbol ranks, preserving equality only.
 int mx=*max_element(cur.begin(),cur.end());vector<int>ren(mx+1,-1);int ct=0;
 for(int&x:cur){if(ren[x]<0)ren[x]=ct++;x=ren[x];}
 for(int len=1;;len*=2){
  if(len<=tau&&tau<2*len)a=(len==tau?cur:pairRanks(cur,tau-len,m-tau+1));
  if(len<=2*tau&&2*tau<2*len){ctx=(len==2*tau?cur:pairRanks(cur,2*tau-len,m-2*tau+1));break;}
  cur=pairRanks(cur,len,m-2*len+1);
 }
 return{move(a),move(ctx)};
}
vector<int> anchors(vector<int>const&w,int tau,bool greedy,mt19937 &rng,vector<long long>const*weights=nullptr){
 int m=w.size();if(m<2*tau)return {};
 auto [a,ctx]=gramContextRanks(w,tau);
 int q=1+*max_element(a.begin(),a.end()),cq=1+*max_element(ctx.begin(),ctx.end());
 vector<int>rep(q,-1),crep(cq,-1);vector<I>cw(cq);
 for(int j=0;j<(int)a.size();j++)if(rep[a[j]]<0)rep[a[j]]=j;
 for(int i=0;i<(int)ctx.size();i++){if(crep[ctx[i]]<0)crep[ctx[i]]=i;cw[ctx[i]]+=weights?(*weights)[i]:1;}
 vector<char>cat(q,2);vector<uint64_t>prior(q);
 for(int x=0;x<q;x++){
  int j=rep[x];
  if(smallper(w,j,j+tau,tau/3)<0)
   cat[x]=(smallper(w,j,j+tau-1,tau/3)>0||smallper(w,j+1,j+tau,tau/3)>0)?0:1;
  prior[x]=((uint64_t)rng()<<32)|rng();
 }
 vector<char>out(cq);
 auto lessc=[&](int x,int y){if(cat[x]!=cat[y])return cat[x]<cat[y];if(cat[x]==0)return x<y;if(prior[x]!=prior[y])return prior[x]<prior[y];return x<y;};
 vector<Win>wins;vector<I>score(q);vector<int>last(q,-1),degree(q);
 I den=1;for(int j=2;j<=tau+1;j++){long long g=std::gcd((long long)(den%j),(long long)j);den=den/g*j;}
 for(int c=0;c<cq;c++){
  int i=crep[c],e1=a[i],e2=a[i+tau],best=e1;bool C=false,ord=false,per=false;
  for(int j=i;j<=i+tau;j++){int x=a[j];if(lessc(x,best))best=x;C|=cat[x]==0;ord|=cat[x]==1;per|=cat[x]==2;}
  if(C||!ord||!greedy){if(cat[best]!=2&&(best==e1||best==e2))out[c]=1;continue;}
  if(per)throw runtime_error("no-C mixed periodic window");
  int tmp[33],sz=0,wi=wins.size();
  for(int j=i;j<=i+tau;j++){int x=a[j];if(last[x]!=c){last[x]=c;tmp[sz++]=x;}}
  I unit=den*cw[c],base=-((e1==e2?1:2)*unit/sz);
  for(int j=0;j<sz;j++){int x=tmp[j];degree[x]++;score[x]+=base+((x==e1||x==e2)?unit:0);}
  wins.push_back({i,c,e1,e2,base,unit,false});
 }
 if(greedy){
  vector<size_t>off(q+1);for(int x=0;x<q;x++)off[x+1]=off[x]+degree[x];
  vector<int>inc(off.back());auto ptr=off;fill(last.begin(),last.end(),-1);
  for(int i=0;i<(int)wins.size();i++){int p=wins[i].pos;for(int j=p;j<=p+tau;j++){int x=a[j];if(last[x]!=i){last[x]=i;inc[ptr[x]++]=i;}}}
  fill(last.begin(),last.end(),-1);
  deque<int>active;vector<char>done(q);
  for(int x=0;x<q;x++)if(cat[x]==1&&score[x]<=0)active.push_back(x);
  int remaining=0;for(char c:cat)remaining+=c==1;
  while(remaining){
   while(!active.empty()&&(done[active.front()]||score[active.front()]>0))active.pop_front();
   if(active.empty())throw runtime_error("no greedy nonpositive");
   int x=active.front();active.pop_front();done[x]=1;remaining--;
   for(size_t ix=off[x];ix<off[x+1];ix++){
    int i=inc[ix];auto&v=wins[i];if(v.done)continue;v.done=true;out[v.ctx]=(x==v.e1||x==v.e2);
    for(int j=v.pos;j<=v.pos+tau;j++){int y=a[j];if(last[y]==i)continue;last[y]=i;I old=score[y];score[y]-=v.base+((y==v.e1||y==v.e2)?v.unit:0);if(!done[y]&&old>0&&score[y]<=0)active.push_back(y);}
   }
  }
 }
 vector<int>ret;for(int i=0;i<(int)ctx.size();i++)if(out[ctx[i]])ret.push_back(i);return ret;
}
struct Name{vector<int>v;int k=0;}; // k=0 ordinary, k>0 power
struct Trie{
 struct Node{int p=-1,t=-1,c=0,h=-1;};
 vector<Node> a={{}};unordered_map<uint64_t,int> mp;
 int next(int p,int c,bool create){
  uint64_t k=(uint64_t(uint32_t(p))<<32)|uint32_t(c);
  auto it=mp.find(k);if(it!=mp.end())return it->second;
  if(!create)return -1;int i=a.size();mp[k]=i;a.push_back({p,c,0,-1});return i;
 }
 void insert(vector<int>const&w,bool rev){int p=0;for(int i=0;i<(int)w.size();i++){p=next(p,w[rev?w.size()-1-i:i],true);a[p].c++;}}
 void compile(Grammar &g,vector<int>const&old,int th,bool rev){for(int i=1;i<(int)a.size();i++)if(a[i].c>=th){auto&v=a[i];int x=old[v.t];if(v.p==0)v.h=x;else{int y=a[v.p].h;if(y<0)throw runtime_error("missing parent");v.h=rev?g.add({x,y}):g.add({y,x});}}}
 vector<int>handles(vector<int>const&w,bool rev){vector<int> h={-1};int p=0;for(int i=0;i<(int)w.size();i++){p=next(p,w[rev?w.size()-1-i:i],false);if(p<0||a[p].h<0)break;h.push_back(a[p].h);}return h;}
};
struct State{vector<int>w,old;};
State macro(State const&s,Grammar &g,int tau,int K,int freq,bool greedy,mt19937&rng,long long &powers,long long &shortCost,vector<Copy>*copies=nullptr,long long* peakExplicit=nullptr,bool useWeights=true,bool rawCutoff=false){
 auto const&w=s.w;int m=w.size();vector<long long>weights;
 if(copies&&useWeights){
  int total=0;for(auto c:*copies)total+=c.r-c.l;
  int expl=m-total;vector<long long>diff(m+1);long long global=expl+(long long)tau*copies->size();
  auto add=[&](int l,int r){l=max(l,0);r=min(r,m);if(l<r){diff[l]+=m;diff[r]-=m;}};
  int pos=0;for(auto c:*copies){add(pos,c.l);add(c.l,c.l+2*tau);add(c.r-4*tau,c.r);pos=c.r;}add(pos,m);
  weights.resize(m);long long val=0;for(int i=0;i<m;i++){val+=diff[i];weights[i]=global+val;}
 }
 auto aa=anchors(w,tau,greedy,rng,copies&&useWeights?&weights:nullptr);
 if(aa.empty()||aa.front()!=0)aa.insert(aa.begin(),0);aa.push_back(m);
 vector<Name>names;unordered_map<vector<int>,int,VH> ids;
 vector<int>nw,at(m+1,-1);
 auto emit=[&](vector<int>v,int k){
  vector<int>key=v;key.push_back(-1);key.push_back(k);
  auto it=ids.find(key);if(it!=ids.end()){nw.push_back(it->second);return;}
  int h=names.size();ids.emplace(move(key),h);names.push_back({move(v),k});nw.push_back(h);
 };
 auto ord=[&](int l,int r){if(l<r)emit(vector<int>(w.begin()+l,w.begin()+r),0);};
 for(int z=1;z<(int)aa.size();z++){
  int a=aa[z-1],b=aa[z];at[a]=nw.size();if(b-a<=6*tau){ord(a,b);continue;}
  int l=a+1,r=b-2*tau,p=smallper(w,l,r,tau/3);
  if(p<0)throw runtime_error("long gap not periodic");
  vector<int>rot(w.begin()+l,w.begin()+l+p),best=rot;int shift=0;
  for(int j=1;j<p;j++){rotate(rot.begin(),rot.begin()+1,rot.end());if(rot<best){best=rot;shift=j;}}
  int u=l+shift,k=(r-u)/p,v=u+p*k;
  if(rawCutoff?(v-u<K*tau||k<2):(k<K))ord(a,b);
  else{ord(a,u);emit(move(best),k);ord(v,b);}
 }
 at[m]=nw.size();
 if(copies){
  vector<Copy>newCopies;long long size=0;
  for(auto c:*copies){auto it=lower_bound(aa.begin(),aa.end(),c.l+tau),jt=upper_bound(aa.begin(),aa.end(),c.r-3*tau);
   if(it==aa.end()||jt==aa.begin())continue;--jt;int l=*it,r=*jt;if(l>=r)continue;
   int src=c.a+l-c.l,sr=c.a+r-c.l;
   if(at[l]<0||at[r]<0||at[src]<0||at[sr]<0)throw runtime_error("copy anchor not aligned");
   if(at[r]-at[l]!=at[sr]-at[src]||at[src]>=at[l])throw runtime_error("copy length/source order mismatch");
   for(int j=0;j<at[r]-at[l];j++)if(nw[at[l]+j]!=nw[at[src]+j])throw runtime_error("copy core token mismatch");
   newCopies.push_back({at[l],at[r],at[src]});size+=at[r]-at[l];
  }
  *copies=move(newCopies);long long expl=nw.size()-size;
  if((long long)names.size()>expl)throw runtime_error("distinct name lacks earliest explicit occurrence");
  if(peakExplicit)*peakExplicit=max(*peakExplicit,expl);
 }
 Trie pre,suf;for(auto &v:names){pre.insert(v.v,false);suf.insert(v.v,true);}
 long long before=g.cost;pre.compile(g,s.old,freq,false);suf.compile(g,s.old,freq,true);
 vector<int>h(names.size());
 unordered_map<vector<int>,vector<int>,VH> pg;
 unordered_map<vector<int>,int,VH> base;
 for(int i=0;i<(int)names.size();i++){
  auto&v=names[i];int len=v.v.size(),u0=-1;
  auto it=base.find(v.v);
  if(it!=base.end())u0=it->second;
  else{
   auto a=pre.handles(v.v,false),b=suf.handles(v.v,true);
   int p=a.size()-1,q=min((int)b.size()-1,len-p);
   vector<int>rhs;if(p)rhs.push_back(a[p]);for(int j=p;j<len-q;j++)rhs.push_back(s.old[v.v[j]]);if(q)rhs.push_back(b[q]);
   u0=g.add(move(rhs));base[v.v]=u0;
  }
  if(v.k)pg[v.v].push_back(i);
  else h[i]=u0;
 }
 shortCost+=g.cost-before;
 for(auto&[beta,ls]:pg){
  sort(ls.begin(),ls.end(),[&](int i,int j){return names[i].k<names[j].k;});
  int b=base.at(beta),prev=0,prior=-1,M=names[ls.back()].k;
  vector<int>dbl={b};for(long long k=2;k<=M;k*=2)dbl.push_back(g.add({dbl.back(),dbl.back()}));
  for(int i:ls){int k=names[i].k,handle=g.compileGap(dbl,k-prev);h[i]=prior<0?handle:g.add({prior,handle});prev=k;prior=h[i];powers++;}
 }
 return {move(nw),move(h)};
}
State pairrun(State const&s,Grammar &g,mt19937&rng){
 vector<int>r;vector<int>rh;
 map<pair<int,int>,int>run;
 for(int i=0,j=0;i<(int)s.w.size();i=j){
  j=i+1;while(j<(int)s.w.size()&&s.w[j]==s.w[i])j++;
  pair<int,int>k={s.w[i],j-i};auto it=run.find(k);int h;
  if(it!=run.end())h=it->second;
  else{h=rh.size();run[k]=h;rh.push_back(g.pow(s.old[k.first],k.second));}
  r.push_back(h);
 }
 if(r.size()<=1)return{move(r),move(rh)};
 vector<char> best(rh.size());int mx=-1;
 for(int it=0;it<16;it++){vector<char>c(rh.size());for(char&x:c)x=rng()&1;int s=0;for(int j=1;j<(int)r.size();j++)s+=!c[r[j-1]]&&c[r[j]];if(s>mx){mx=s;best=move(c);}}
 if(mx==0){best[r[0]]=0;best[r[1]]=1;}
 map<pair<int,int>,int>mp;vector<int>nw,nh;
 for(int i=0;i<(int)r.size();){
  int x=r[i],y=-1; if(i+1<(int)r.size()&&!best[x]&&best[r[i+1]])y=r[i+1];
  auto k=make_pair(x,y);auto it=mp.find(k);int h;
  if(it!=mp.end())h=it->second;
  else{h=nh.size();mp[k]=h;nh.push_back(y<0?rh[x]:g.add({rh[x],rh[y]}));}
  nw.push_back(h);i+=(y>=0?2:1);
 }
 return{move(nw),move(nh)};
}
vector<int>data(string name,int n){
 mt19937 rng(132);vector<int>a(n);
 if(name=="randomDNA"){for(int&x:a)x=rng()%4;}
 else if(name=="period127"){vector<int>b(127);for(int&x:b)x=rng()%4;for(int i=0;i<n;i++)a[i]=b[i%127];}
 else if(name=="runs"){for(int i=0,k=0;i<n;k++){int d=min(n-i,1+(int)(rng()%1024));fill(a.begin()+i,a.begin()+i+d,k%3);i+=d;}}
 else if(name=="thueMorse"){for(int i=0;i<n;i++)a[i]=__builtin_parity((unsigned)i);}
 else if(name=="fibonacci"){vector<int>b{0},c{0,1};while(c.size()<(size_t)n){auto d=c;d.insert(d.end(),b.begin(),b.end());b=move(c);c=move(d);}copy(c.begin(),c.begin()+n,a.begin());}
 else if(name=="copyMutate"){vector<int>b(1024);for(int&x:b)x=rng()%4;for(int i=0;i<n;i++)a[i]=rng()%100==0?rng()%4:b[i%1024];}
 else if(name=="nestedCopies"){
  vector<int>b(64);for(int&x:b)x=rng()%4;
  while(b.size()<(size_t)n){int len=b.size(),l=rng()%len,r=l+1+rng()%(len-l);auto c=b;c.insert(c.end(),b.begin()+l,b.begin()+r);c.insert(c.end(),b.begin(),b.end());b=move(c);}
  copy(b.begin(),b.begin()+n,a.begin());
 }else throw runtime_error("bad dataset");
 return a;
}

int lz77(vector<int>const&a,vector<Copy>*copies=nullptr){
 int n=a.size();vector<int>sa(n),r=a,t(n),nr(n);iota(sa.begin(),sa.end(),0);
 for(int k=1;k<n;k*=2){
  int maxc=max(n+1,257);vector<int>cnt(maxc);
  auto radix=[&](int shift){
   fill(cnt.begin(),cnt.end(),0);for(int i:sa)cnt[i+shift<n?r[i+shift]+1:0]++;
   int p=0;for(int&x:cnt){int y=x;x=p;p+=y;}
   for(int i:sa)t[cnt[i+shift<n?r[i+shift]+1:0]++]=i;sa.swap(t);
  };
  radix(k);radix(0);nr[sa[0]]=0;
  for(int j=1;j<n;j++){int p=sa[j-1],q=sa[j];nr[q]=nr[p]+(r[p]!=r[q]||(p+k<n?r[p+k]:-1)!=(q+k<n?r[q+k]:-1));}
  r.swap(nr);if(r[sa.back()]==n-1)break;if(k>n/2)break;
 }
 for(int j=0;j<n;j++)r[sa[j]]=j;
 vector<int>lcp(n);for(int i=0,h=0;i<n;i++){int j=r[i];if(!j){h=0;continue;}int p=sa[j-1];while(i+h<n&&p+h<n&&a[i+h]==a[p+h])h++;lcp[j]=h;if(h)h--;}
 vector<int>L(n,-1),R(n,-1),st;
 for(int j=0;j<n;j++){while(!st.empty()&&sa[st.back()]>sa[j])st.pop_back();if(!st.empty())L[j]=st.back();st.push_back(j);}
 st.clear();for(int j=n-1;j>=0;j--){while(!st.empty()&&sa[st.back()]>sa[j])st.pop_back();if(!st.empty())R[j]=st.back();st.push_back(j);}
 int m=1;while(m<n)m*=2;vector<int>seg(2*m,n);
 for(int j=0;j<n;j++)seg[m+j]=lcp[j];for(int j=m-1;j>0;j--)seg[j]=min(seg[2*j],seg[2*j+1]);
 auto rmq=[&](int x,int y){if(x>y)swap(x,y);int ans=n;for(x+=m+1,y+=m+1;x<y;x/=2,y/=2){if(x&1)ans=min(ans,seg[x++]);if(y&1)ans=min(ans,seg[--y]);}return ans;};
 int z=0;
 for(int i=0;i<n;){int j=r[i],p=0,src=-1;if(L[j]>=0){int k=rmq(L[j],j);if(k>p){p=k;src=sa[L[j]];}}if(R[j]>=0){int k=rmq(j,R[j]);if(k>p){p=k;src=sa[R[j]];}}if(copies&&p>0)copies->push_back({i,i+p,src});i+=max(p,1);z++;}
 return z;
}


// RePair reference: choose highest live adjacent-pair frequency; replace
// all disjoint occurrences left-to-right. Lazy occurrence lists are deduped
// and cleared on selection. This is a transparent baseline, not tuned RePair.
tuple<int,int,int> repair(vector<int>const&a,Grammar&g){
 struct Entry{int count=0,version=0;vector<int>p;int handle=-1;};
 struct Hit{int c,v;uint64_t k;bool operator<(Hit const&o)const{return tie(c,k,v)<tie(o.c,o.k,o.v);}};
 unordered_map<uint64_t,Entry> mp;priority_queue<Hit>pq;
 int n=a.size(),steps=0;vector<int>word=a,pr(n),ne(n);vector<char>alive(n,1);
 for(int i=0;i<n;i++){pr[i]=i-1;ne[i]=(i+1<n?i+1:-1);}
 auto key=[&](int i){return (uint64_t(uint32_t(word[i]))<<32)|uint32_t(word[ne[i]]);};
 auto upd=[&](int i,int d){if(i<0||ne[i]<0)return;auto k=key(i);auto&e=mp[k];e.count+=d;e.version++;if(d>0)e.p.push_back(i);if(e.count>=2)pq.push({e.count,e.version,k});};
 for(int i=0;i+1<n;i++)upd(i,1);
 while(!pq.empty()){
  Hit top=pq.top();pq.pop();auto it=mp.find(top.k);if(it==mp.end())continue;
  auto&e=it->second;if(e.count!=top.c||e.version!=top.v||e.count<2)continue;
  vector<int>v;v.reserve(e.count);
  for(int i:e.p)if(alive[i]&&ne[i]>=0&&key(i)==top.k)v.push_back(i);
  sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());
  if((int)v.size()!=e.count)throw runtime_error("RePair adjacency count mismatch");
  vector<int>chosen;int last=-1;for(int i:v)if(i!=last){chosen.push_back(i);last=ne[i];}
  if(chosen.size()<2){e.p=move(v);continue;}
  int handle=e.handle;if(handle<0){handle=g.add({int(top.k>>32),int(uint32_t(top.k))});e.handle=handle;}
  e.p.clear();
  // No use of the reference 'e' after map updates (rehash may invalidate it).
  for(int x:chosen){
   if(!alive[x]||ne[x]<0||key(x)!=top.k)throw runtime_error("chosen RePair occurrence unexpectedly invalid");
   int y=ne[x],l=pr[x],r=ne[y];upd(l,-1);upd(x,-1);upd(y,-1);
   word[x]=handle;alive[y]=0;ne[x]=r;if(r>=0)pr[r]=x;
   upd(l,1);upd(x,1);
  }
  steps++;
 }
 vector<int>v;for(int i=0;i>=0;i=ne[i])v.push_back(word[i]);
 int residual=v.size();return {g.add(move(v)),steps,residual};
}


// Exact intrusive RePair comparator, same count/key tie as repair().
tuple<int,int,int> repair_intrusive(vector<int>const&a,Grammar&g) {
 struct Entry { uint64_t key; int count=0,hcount=0,head=-1,heap=-1,handle=-1; bool dirty=false; };
 struct PairMap {
  vector<int> table=vector<int>(16,-1); vector<Entry> entries;
  static uint64_t hash(uint64_t x){ x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31); }
  void put(int i){size_t p=hash(entries[i].key)&(table.size()-1);while(table[p]>=0)p=(p+1)&(table.size()-1);table[p]=i;}
  int get(uint64_t k){
   if((entries.size()+1)*10>table.size()*7){table.assign(table.size()*2,-1);for(int i=0;i<(int)entries.size();++i)put(i);}
   size_t p=hash(k)&(table.size()-1);while(table[p]>=0){int i=table[p];if(entries[i].key==k)return i;p=(p+1)&(table.size()-1);}
   int i=entries.size();entries.push_back({k});table[p]=i;return i;
  }
 } map;
 auto &E=map.entries;
 int n=a.size(),steps=0;
 vector<int> word=a,prev(n),next(n),left(n,-1),right(n,-1),pid(n,-1),heap,dirty,chosen;
 for(int i=0;i<n;i++){prev[i]=i-1;next[i]=i+1<n?i+1:-1;}
 auto key=[&](int i){return (uint64_t(uint32_t(word[i]))<<32)|uint32_t(word[next[i]]);};
 auto less=[&](int x,int y){return tie(E[x].hcount,E[x].key)<tie(E[y].hcount,E[y].key);};
 auto sw=[&](int i,int j){swap(heap[i],heap[j]);E[heap[i]].heap=i;E[heap[j]].heap=j;};
 auto up=[&](int p){while(p&&less(heap[(p-1)/2],heap[p])){sw(p,(p-1)/2);p=(p-1)/2;}return p;};
 auto down=[&](int p){while(2*p+1<(int)heap.size()){int q=2*p+1;if(q+1<(int)heap.size()&&less(heap[q],heap[q+1]))++q;if(!less(heap[p],heap[q]))break;sw(p,q);p=q;}};
 auto erase=[&](int id){int p=E[id].heap;if(p<0)return;int j=heap.size()-1;if(p!=j)sw(p,j);heap.pop_back();E[id].heap=-1;if(p<(int)heap.size())down(up(p));};
 auto mark=[&](int id){if(!E[id].dirty){E[id].dirty=true;dirty.push_back(id);}};
 auto flush=[&](){
  for(int id:dirty){auto &e=E[id];e.dirty=false;
   if(e.count<2){erase(id);e.hcount=e.count;continue;}
   e.hcount=e.count;
   if(e.heap<0){e.heap=heap.size();heap.push_back(id);up(e.heap);}
   else down(up(e.heap));
  }dirty.clear();
 };
 auto add=[&](int i){
  if(i<0||next[i]<0)return;
  if(pid[i]>=0)throw runtime_error("duplicate occurrence");
  int id=map.get(key(i));auto &e=E[id];pid[i]=id;
  left[i]=-1;right[i]=e.head;if(e.head>=0)left[e.head]=i;e.head=i;e.count++;mark(id);
 };
 auto del=[&](int i){
  if(i<0||next[i]<0)return;
  int id=pid[i];if(id<0)throw runtime_error("missing occurrence");auto &e=E[id];
  if(left[i]>=0)right[left[i]]=right[i];else e.head=right[i];
  if(right[i]>=0)left[right[i]]=left[i];
  pid[i]=left[i]=right[i]=-1;e.count--;mark(id);
 };
 for(int i=0;i+1<n;i++)add(i);flush();
 while(!heap.empty()){
  int id=heap.front();uint64_t k=E[id].key;erase(id);chosen.clear();
  int xval=int(k>>32),yval=int(uint32_t(k));
  if(xval!=yval){for(int i=E[id].head;i>=0;i=right[i])chosen.push_back(i);}
  else {
   for(int i=E[id].head;i>=0;i=right[i])if(prev[i]<0||word[prev[i]]!=xval){
    for(int j=i;j>=0&&pid[j]==id;){
     chosen.push_back(j);j=next[next[j]]; // current pair exists, its successor may be final
    }
   }
  }
  if(chosen.size()<2)continue;
  int handle=E[id].handle;if(handle<0){handle=g.add({xval,yval});E[id].handle=handle;}
  for(int x:chosen){
   if(pid[x]!=id||next[x]<0)throw runtime_error("invalid replacement");
   int y=next[x],l=prev[x],r=next[y];del(l);del(x);del(y);
   word[x]=handle;next[x]=r;if(r>=0)prev[r]=x;
   add(l);add(x);
  }
  flush();steps++;
 }
 vector<int>v;for(int i=0;i>=0;i=next[i])v.push_back(word[i]);
 int residual=v.size();return {g.add(move(v)),steps,residual};
}

// Factor frequent adjacent pairs in the existing grammar RHSs only.
// Each replacement saves k >= 2 RHS symbols and adds one two-symbol
// helper. All containing rules already depend on both pair operands;
// insertion preserves acyclicity. New helper RHSs are not in this pass.
vector<int> postorder(Grammar const&g,int root){
 vector<char>state(g.r.size());vector<pair<int,int>>st={{root,0}};state[root]=1;vector<int>order;
 while(!st.empty()){auto &[x,i]=st.back();if(i==(int)g.r[x].size()){state[x]=2;order.push_back(x);st.pop_back();continue;}int y=g.r[x][i++];if(state[y]==1)throw runtime_error("grammar cycle");if(!state[y]){state[y]=1;st.push_back({y,0});}}
 return order;
}
void factorRHS(Grammar&g,int root){
 struct Entry{int count=0,version=0;vector<int>p;int handle=-1;};
 struct Hit{int c,v;uint64_t k;bool operator<(Hit const&o)const{return tie(c,k,v)<tie(o.c,o.k,o.v);}};
 unordered_map<uint64_t,Entry>mp;priority_queue<Hit>pq;
 auto order=postorder(g,root);vector<int>start(g.r.size(),-1),word,pr,ne;
 for(int x:order){if(g.r[x].empty())continue;int at=word.size();start[x]=at;for(int j=0;j<(int)g.r[x].size();j++){word.push_back(g.r[x][j]);pr.push_back(j?at+j-1:-1);ne.push_back(j+1<(int)g.r[x].size()?at+j+1:-1);}}
 int n=word.size();vector<char>alive(n,1);
 auto key=[&](int i){return (uint64_t(uint32_t(word[i]))<<32)|uint32_t(word[ne[i]]);};
 auto upd=[&](int i,int d){if(i<0||ne[i]<0)return;auto k=key(i);auto&e=mp[k];e.count+=d;e.version++;if(d>0)e.p.push_back(i);if(e.count>=2)pq.push({e.count,e.version,k});};
 for(int i=0;i<n;i++)if(ne[i]>=0)upd(i,1);
 while(!pq.empty()){
  auto top=pq.top();pq.pop();auto it=mp.find(top.k);if(it==mp.end())continue;auto&e=it->second;
  if(e.count!=top.c||e.version!=top.v||e.count<2)continue;
  vector<int>v;v.reserve(e.count);for(int i:e.p)if(alive[i]&&ne[i]>=0&&key(i)==top.k)v.push_back(i);
  sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());
  if((int)v.size()!=e.count)throw runtime_error("RHS factor count mismatch");
  vector<int>chosen;int last=-1;for(int i:v)if(i!=last){chosen.push_back(i);last=ne[i];}
  if(chosen.size()<2){e.p=move(v);continue;}
  int h=e.handle;if(h<0){h=g.add({int(top.k>>32),int(uint32_t(top.k))});e.handle=h;}
  e.p.clear();
  for(int x:chosen){if(!alive[x]||ne[x]<0||key(x)!=top.k)throw runtime_error("RHS factor invalid occurrence");
   int y=ne[x],l=pr[x],r=ne[y];upd(l,-1);upd(x,-1);upd(y,-1);word[x]=h;alive[y]=0;ne[x]=r;if(r>=0)pr[r]=x;upd(l,1);upd(x,1);}
 }
 for(int x:order)if(start[x]>=0){vector<int>v;for(int i=start[x];i>=0;i=ne[i])v.push_back(word[i]);g.r[x]=move(v);}
 g.cost=0;for(auto&v:g.r)g.cost+=v.size();
}
// Remove unreachable rules, merge exact structurally equal RHSs, bypass aliases.
// Postorder works even if a new helper's numeric ID follows an old parent.
int canonicalize(Grammar &g,int root,int sig){
 auto order=postorder(g,root);vector<int>mapid(g.r.size(),-1);Grammar out(sig);
 unordered_map<vector<int>,int,VH>intern;
 for(int x:order){if(g.r[x].empty()){if(x>=sig)throw runtime_error("empty nonterminal");mapid[x]=x;continue;}
  vector<int>v;for(int y:g.r[x]){if(mapid[y]<0)throw runtime_error("bad postorder");v.push_back(mapid[y]);}
  if(v.size()==1){mapid[x]=v[0];continue;}
  auto it=intern.find(v);if(it!=intern.end())mapid[x]=it->second;
  else{int h=out.add(v);intern.emplace(move(v),h);mapid[x]=h;}
 }
 int rr=mapid[root];g=move(out);return rr;
}
// Inline every reachable non-root variable referenced exactly once.
// Traverse each discarded definition only in its unique user's expansion.
void inlineSingle(Grammar&g,int root){
 auto order=postorder(g,root);vector<int>uses(g.r.size());for(int x:order)for(int y:g.r[x])uses[y]++;
 auto old=g.r; // simple reference implementation, O(reachable RHS)
 for(int x:order)if(x==root||uses[x]>=2){
  if(old[x].empty())continue;vector<int>rhs,stack;
  for(auto it=old[x].rbegin();it!=old[x].rend();++it)stack.push_back(*it);
  while(!stack.empty()){int y=stack.back();stack.pop_back();
   if(uses[y]==1&&!old[y].empty()){for(auto it=old[y].rbegin();it!=old[y].rend();++it)stack.push_back(*it);}
   else rhs.push_back(y);
  }
  g.r[x]=move(rhs);
 }
}
int postprocess(Grammar&g,int root,int sig,int rounds=1){
 long long before=g.reachable(root);root=canonicalize(g,root,sig);
 for(int t=0;t<rounds;t++){
  inlineSingle(g,root);root=canonicalize(g,root,sig);
  factorRHS(g,root);root=canonicalize(g,root,sig);
 }
 inlineSingle(g,root);root=canonicalize(g,root,sig);
 if(g.reachable(root)>before)throw runtime_error("postprocess increased size");
 return root;
}

// Try several append-only macro deltas against exactly the same grammar
// prefix, then commit the chosen one. No cloning of the accumulated grammar.
bool adaptiveStep(State&s,Grammar&g,vector<Copy>&copies,mt19937&rng,
                  long long &powers,long long &sc,long long &peak,int& tried){
 struct Candidate{int tau,K,freq;bool lz,raw;};
 vector<Candidate>cfg={{6,32,4,false,false},{8,64,8,false,false},{12,32,4,true,false},{16,64,8,false,false},{8,6,4,true,true},{16,6,8,false,true}};
 size_t baseN=g.r.size();long long baseCost=g.cost;int m=s.w.size();
 double bestScore=numeric_limits<double>::infinity();int bestM=m;
 State bst;vector<Copy>bcp;vector<vector<int>>delta;
 long long bp=0,bc=0,bpeak=peak,bd=0;
 for(auto c:cfg){
  if(m<=2&&c.tau!=cfg[0].tau)continue;
  tried++;vector<Copy>cp=copies;long long p=0,cost=0,pk=peak;
  State v=macro(s,g,c.tau,c.K,c.freq,true,rng,p,cost,&cp,&pk,c.lz,c.raw);
  int nm=v.w.size();long long d=g.cost-baseCost;
  double score=nm<m?double(d)/log2(double(m)/nm):numeric_limits<double>::infinity();
  if(nm<m&&(score<bestScore-1e-12||(abs(score-bestScore)<1e-12&&nm<bestM))){
   bestScore=score;bestM=nm;bst=move(v);bcp=move(cp);delta.clear();
   for(size_t j=baseN;j<g.r.size();j++)delta.push_back(move(g.r[j]));
   bp=p;bc=cost;bpeak=pk;bd=d;
  }
  g.r.resize(baseN);g.cost=baseCost; // rollback candidate only
 }
 if(bestM>=m)return false;
 if(m<=32&&bd+bestM>=m)return false; // literal residual cheaper now
 for(auto&v:delta)g.r.push_back(move(v));g.cost=baseCost+bd;
 s=move(bst);copies=move(bcp);powers+=bp;sc+=bc;peak=bpeak;
 return true;
}
struct Result{Grammar g;int root,t,residual,tau,K,freq,trials;long long powers,sc,peak,pre;double build,dec;};
Result runOne(vector<int>const&a,vector<Copy>const&initial,int method,int tau,int K,int freq,bool post,bool rawCutoff=false){
 int sig=1+*max_element(a.begin(),a.end());Grammar g(sig);vector<int>old(sig);iota(old.begin(),old.end(),0);
 State s{a,move(old)};mt19937 rng(44);long long powers=0,sc=0,peak=0;vector<Copy>copies=initial;int t=0,tried=0;
 auto start=chrono::steady_clock::now();int root=-1,residual=-1;
 if(method==4)tie(root,t,residual)=repair_intrusive(a,g);
 else while(s.w.size()>1&&t<32){int m=s.w.size();
  if(method==5){if(!adaptiveStep(s,g,copies,rng,powers,sc,peak,tried))break;}
  else if(method==2)s=pairrun(s,g,rng);
  else s=macro(s,g,tau,K,freq,method!=1,rng,powers,sc,method==3?&copies:nullptr,&peak,true,rawCutoff);
  t++;if((int)s.w.size()>=m)break;
 }
 if(root<0){residual=s.w.size();vector<int>v;for(int x:s.w)v.push_back(s.old[x]);root=g.add(move(v));}
 long long pre=g.reachable(root);
 if(post)root=postprocess(g,root,sig,1);
 double build=chrono::duration<double,milli>(chrono::steady_clock::now()-start).count();
 auto decStart=chrono::steady_clock::now();if(!g.check(root,a))throw runtime_error("wrong expansion");
 double dec=chrono::duration<double,milli>(chrono::steady_clock::now()-decStart).count();
 return {move(g),root,t,residual,tau,K,freq,tried,powers,sc,peak,pre,build,dec};
}

// Tiny ordinary SLP binary format: SGP1, ULEB128 n/sigma/rules/root,
// then each topologically ordered ordinary RHS length and symbol IDs.
void putVar(ostream&out,uint64_t x){while(x>=128){out.put(char((x&127)|128));x>>=7;}out.put(char(x));}
uint64_t getVar(istream&in){
 uint64_t v=0;
 for(unsigned j=0;j<10;j++){int c=in.get();if(c==EOF)throw runtime_error("unexpected end of SLP");unsigned u=(unsigned char)c;if(j==9&&(u&254))throw runtime_error("integer overflow");v|=uint64_t(u&127)<<(7*j);if(!(u&128))return v;}
 throw runtime_error("bad integer");
}
void saveSLP(string file,Grammar&g,int root,int sig,size_t n){
 root=canonicalize(g,root,sig);ofstream out(file,ios::binary);if(!out)throw runtime_error("cannot create SLP output");
 out.write("SGP1",4);putVar(out,n);putVar(out,sig);putVar(out,g.r.size()-sig);putVar(out,root);
 for(int x=sig;x<(int)g.r.size();x++){putVar(out,g.r[x].size());for(int y:g.r[x]){if(y<0||y>=x)throw runtime_error("non-topological serialization");putVar(out,y);}}
 if(!out)throw runtime_error("SLP write failed");
}
void decompressFile(string src,string dst){
 ifstream in(src,ios::binary);if(!in)throw runtime_error("cannot open SLP");char magic[4];if(!in.read(magic,4)||memcmp(magic,"SGP1",4))throw runtime_error("bad SLP magic");
 uint64_t n=getVar(in),sig=getVar(in),rules=getVar(in),root=getVar(in);
 if(!n){if(sig||rules||root)throw runtime_error("invalid empty SLP");ofstream out(dst,ios::binary);if(!out)throw runtime_error("cannot create empty output");cout<<"decoded_bytes=0\n";return;}
 if(!sig||sig>256||rules>uint64_t(INT_MAX)-sig||root>=rules+sig)throw runtime_error("invalid SLP header");
 Grammar g(sig);uint64_t rhsTotal=0;
 for(uint64_t i=0;i<rules;i++){uint64_t len=getVar(in);if(!len||len>n||len>INT_MAX||rhsTotal>UINT64_MAX-len)throw runtime_error("invalid RHS length");rhsTotal+=len;vector<int>v;v.reserve(len);for(uint64_t j=0;j<len;j++){uint64_t x=getVar(in);if(x>=sig+i)throw runtime_error("invalid grammar reference");v.push_back(int(x));}g.r.push_back(move(v));}
 ofstream out(dst,ios::binary);if(!out)throw runtime_error("cannot create decompressed output");
 vector<int>st={int(root)};uint64_t size=0;
 while(!st.empty()){int x=st.back();st.pop_back();if(x<(int)sig){if(size>=n)throw runtime_error("expanded length exceeds header");out.put(char(x));size++;}else for(auto it=g.r[x].rbegin();it!=g.r[x].rend();++it)st.push_back(*it);}
 if(size!=n||!out)throw runtime_error("decoded length/write mismatch");
 cout<<"decoded_bytes="<<size<<"\n";
}

// Integer lower-bound certificate. If x=num/den <= g, define
// r_x=1+ceil(log2(n/x)), h=ceil(log2(2+r_x)).
// threshold=floor(8*x*r_x/h) is conservative and exact.
uint64_t certThreshold(uint64_t n,uint64_t num,uint64_t den){
 if(!num)return 0;
 uint64_t target=n*den,v=num;int l=0;
 while(v<target){v*=2;l++;}
 int r=1+l,h=0,z=1;while(z<2+r){z*=2;h++;}
 return 8*num*r/(den*h);
}
struct DeltaCert{uint64_t num=0,den=1,threshold=0;int k=0;bool accepted=false;};
DeltaCert distinctCertificate(vector<int>const&a,uint64_t rhs){
 DeltaCert best;int n=a.size();if(!n){best.accepted=true;return best;}
 vector<int>r=a,ren(256,-1);int c=0;for(int&x:r){if(ren[x]<0)ren[x]=c++;x=ren[x];}
 for(int k=1;;k*=2){
  uint64_t d=1+*max_element(r.begin(),r.end());
  if(d*best.den>best.num*uint64_t(k)){best.num=d;best.den=k;best.k=k;best.threshold=certThreshold(n,d,k);}
  if(rhs<=best.threshold){best.accepted=true;return best;}
  if(k>=64||k>n/2)break;
  r=pairRanks(r,k,n-2*k+1);
 }
 return best;
}
void compressFile(string src,string dst,bool fast){
 auto t0=chrono::steady_clock::now();ifstream in(src,ios::binary);if(!in)throw runtime_error("cannot open input");
 vector<int>a;char c;while(in.get(c)){if(a.size()>=100000000)throw runtime_error("prototype supports at most 100 million input bytes");a.push_back((unsigned char)c);}
 if(a.empty()){
  ofstream out(dst,ios::binary);if(!out)throw runtime_error("cannot create output");
  out.write("SGP1",4);for(int i=0;i<4;i++)putVar(out,0);out.close();
  cout<<"method=empty\ninput_bytes=0\nencoded_bytes=8\nordinary_rhs_symbols=0\ncertificate_kind=empty\nsize_certificate_passed=yes\nverified=yes\n";return;
 }
 int sig=1+*max_element(a.begin(),a.end());
 struct C{int method,tau,K,freq;bool raw;const char*name;};
 vector<C>cfg={{4,16,64,8,false,"repair-intrusive"},{2,8,64,8,false,"pair-run"},{0,8,64,8,false,"macro-greedy-tau8"},{0,16,6,4,true,"macro-raw-tau16"},{3,8,6,4,true,"macro-lz-raw-tau8"}};
 if(!fast)cfg.push_back({5,16,64,8,false,"macro-adaptive"});
 optional<Result>best;string who,kind="uncertified";uint64_t threshold=0;int trials=0,z=-1;
 DeltaCert delta;vector<Copy>initial;size_t begin=0;
 auto sizeOf=[&](Result const&r){return max(1LL,r.g.reachable(r.root));};
 // First try the tuned RePair candidate independently of LZ. The k-gram
 // lower bound certifies its measured size without needing the LZ parse.
 if(fast){
  best=runOne(a,initial,4,16,64,8,true);who="repair-intrusive";trials=1;begin=1;
  delta=distinctCertificate(a,sizeOf(*best));threshold=delta.threshold;
  if(delta.accepted)kind="distinct_substrings";
 }
 if(kind=="uncertified"){
  z=lz77(a,&initial);threshold=certThreshold(a.size(),z,1);
  if(fast&&best&&sizeOf(*best)<=threshold)kind="lz77";
  else{
   for(size_t i=begin;i<cfg.size();i++){auto p=cfg[i];auto r=runOne(a,initial,p.method,p.tau,p.K,p.freq,true,p.raw);trials++;
    if(!best||sizeOf(r)<sizeOf(*best)){best=move(r);who=p.name;}
    if(fast&&sizeOf(*best)<=threshold)break;
   }
   if(sizeOf(*best)<=threshold)kind="lz77";
  }
 }
 long long rhs=sizeOf(*best);saveSLP(dst,best->g,best->root,sig,a.size());
 ifstream f(dst,ios::binary|ios::ate);long long bytes=f.tellg();
 double ms=chrono::duration<double,milli>(chrono::steady_clock::now()-t0).count();
 cout<<"method="<<who<<"\ninput_bytes="<<a.size()<<"\nencoded_bytes="<<bytes<<"\nordinary_rhs_symbols="<<rhs
     <<"\nlz77_phrases="<<(z<0?string("not_computed"):to_string(z))
     <<"\ncertificate_kind="<<kind<<"\nsubstring_lower_bound="<<delta.num<<"/"<<delta.den
     <<"\nsubstring_k="<<delta.k<<"\ncandidates="<<trials
     <<"\nsize_certificate_threshold="<<threshold<<"\nsize_certificate_passed="<<(kind!="uncertified"?"yes":"no")
     <<"\nend_to_end_ms="<<ms<<"\nverified=yes\n";
 if(kind=="uncertified")cout<<"note=heuristic result; full deterministic ensemble fallback is not implemented\n";
}
void certificateBench(int N){
 cout<<"dataset,n,rhs,delta_num,delta_den,k,threshold,delta_accepted,build_ms,delta_ms,lz77_if_needed,lz_ms\n";
 int cnt=0,accept=0;
 for(string name:{"period127","runs","fibonacci","thueMorse","copyMutate","nestedCopies","randomDNA"}){
  auto a=data(name,N);vector<Copy>none;auto r=runOne(a,none,4,16,64,8,true);
  int rhs=max(1LL,r.g.reachable(r.root));auto t0=chrono::steady_clock::now();auto d=distinctCertificate(a,rhs);
  double dm=chrono::duration<double,milli>(chrono::steady_clock::now()-t0).count();int z=-1;double lm=0;
  if(!d.accepted){auto t=chrono::steady_clock::now();z=lz77(a);lm=chrono::duration<double,milli>(chrono::steady_clock::now()-t).count();}
  cnt++;accept+=d.accepted;
  cout<<name<<","<<N<<","<<rhs<<","<<d.num<<","<<d.den<<","<<d.k<<","<<d.threshold<<","<<d.accepted<<","<<r.build<<","<<dm<<","<<z<<","<<lm<<"\n";
 }
 cout<<"accepted_fraction="<<accept<<"/"<<cnt<<"\n";
}
int main(int argc,char**argv){
 if(argc==3&&string(argv[1])=="--certificate-bench"){certificateBench(atoi(argv[2]));return 0;}
 if(argc==4&&string(argv[1])=="--decompress"){decompressFile(argv[2],argv[3]);return 0;}
 if(argc==4&&(string(argv[1])=="--compress"||string(argv[1])=="--compress-fast")){compressFile(argv[2],argv[3],string(argv[1])=="--compress-fast");return 0;}
 int N=argc>1?atoi(argv[1]):100000,tau=argc>2?atoi(argv[2]):16,K=argc>3?atoi(argv[3]):64,freq=argc>4?atoi(argv[4]):8;
 if(tau<3||tau>32)throw runtime_error("tau outside benchmark range");
 {mt19937 v(123);for(int t=0;t<500;t++){int n=1+v()%50;vector<int>a(n);for(int &x:a)x=v()%4;int z=0;for(int i=0;i<n;){int b=0;for(int j=0;j<i;j++){int l=0;while(i+l<n&&a[j+l]==a[i+l])l++;b=max(b,l);}i+=max(1,b);z++;}if(z!=lz77(a))throw runtime_error("LZ LPF mismatch"); if(n>=6){int tau=3+v()%(n/2-2);auto [r,c]=gramContextRanks(a,tau);VecIntern x,y;for(int i=0;i<(int)r.size();i++)if(r[i]!=x.get(vector<int>(a.begin()+i,a.begin()+i+tau)))throw runtime_error("gram exact-rank mismatch");for(int i=0;i<(int)c.size();i++)if(c[i]!=y.get(vector<int>(a.begin()+i,a.begin()+i+2*tau)))throw runtime_error("context exact-rank mismatch");}}}
 cout<<"dataset,method,n,lz77,r,tau,K,freq,pre_reachable_rhs,reachable_rhs,normalized_size,power_names,short_rhs,stages,residual,lz_peak_explicit,candidates,build_ms,lz_ms,decompress_ms,verified\n";
 vector<string>datasets={"period127","runs","fibonacci","thueMorse","copyMutate","nestedCopies","randomDNA"};
 if(argc>5)datasets={string("file:")+argv[5]};
 for(string name:datasets){
  vector<int>a;if(name.rfind("file:",0)==0){ifstream f(name.substr(5),ios::binary);if(!f)throw runtime_error("cannot open input file");char ch;while(f.get(ch))a.push_back((unsigned char)ch);N=a.size();if(!N)throw runtime_error("empty input");}else a=data(name,N);
  vector<Copy>initial;auto lzStart=chrono::steady_clock::now();int z=lz77(a,&initial);double lzTime=chrono::duration<double,milli>(chrono::steady_clock::now()-lzStart).count();double rr=1+ceil(log2(double(N)/z)),norm=z*rr/log2(2+rr);
  auto print=[&](string method,Result const&r,int trials,double build,double dec){
   long long size=r.g.reachable(r.root);
   cout<<(name.rfind("file:",0)==0?string("file-corpus"):name)<<","<<method<<","<<N<<","<<z<<","<<rr<<","<<r.tau<<","<<r.K<<","<<r.freq<<","<<r.pre<<","<<size<<","<<size/norm<<","<<r.powers<<","<<r.sc<<","<<r.t<<","<<r.residual<<","<<r.peak<<","<<trials<<","<<build<<","<<lzTime<<","<<dec<<",1\n";
  };
  for(int method:{0,2,3,4}){
   auto r=runOne(a,initial,method,tau,K,freq,false);
   print(method==0?"macro-greedy":method==2?"pair-run":method==3?"macro-lz-greedy":"repair-ref",r,1,r.build,r.dec);
  }
  for(int method:{0,2,3,4}){
   auto r=runOne(a,initial,method,tau,K,freq,true);
   print(method==0?"macro-greedy-post":method==2?"pair-run-post":method==3?"macro-lz-post":"repair-intrusive-post",r,1,r.build,r.dec);
  }
  // A deterministic constant-size adaptive portfolio (no RePair candidate).
  vector<array<int,4>>cfg={{0,6,32,4},{0,8,64,8},{3,8,32,4},{0,16,64,8}};
  optional<Result>best;double build=0,dec=0;
  for(auto c:cfg){auto r=runOne(a,initial,c[0],c[1],c[2],c[3],true);build+=r.build;dec+=r.dec;
   if(!best||r.g.reachable(r.root)<best->g.reachable(best->root))best=move(r);
  }
  print("macro-best-post",*best,cfg.size(),build,dec);
  auto raw=runOne(a,initial,0,tau,6,freq,true,true);print("macro-raw-post",raw,1,raw.build,raw.dec);
  auto adaptive=runOne(a,initial,5,tau,K,freq,true);print("macro-adaptive-raw-post",adaptive,adaptive.trials,adaptive.build,adaptive.dec);
 }
#ifdef _WIN32
 PROCESS_MEMORY_COUNTERS pmc{};
 if(GetProcessMemoryInfo(GetCurrentProcess(),&pmc,sizeof(pmc)))
   cerr<<"overall_peak_working_set_MiB="<<double(pmc.PeakWorkingSetSize)/(1024*1024)<<"\n";
#endif
}
