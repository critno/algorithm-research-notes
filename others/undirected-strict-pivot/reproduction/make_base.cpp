// Positive certificates for the weak two-terminal base reduction. C++17, single process.
// All graphs have numbered edges. Bit e marks presence of edge e in a tree.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <fstream>
using namespace std;
using W=uint64_t;
using Edge=pair<int,int>;
inline W bit(int i){return W(1)<<i;}
inline int first(W a){return __builtin_ctzll(a);}
void check(bool v,const string& msg="validation"){ if(!v)throw runtime_error(msg); }
struct List{
 int n=0; int a[14];
 void add(int j){for(int i=0;i<n;i++)if(a[i]==j)return;check(n<14);a[n++]=j;}
};
inline uint32_t nextrand(uint32_t& s){
 s^=s<<13;s^=s>>17;s^=s<<5;return s;
}
struct Graph{
 int n,m,root;vector<Edge>E;
 vector<W> trees;
 unordered_map<W,int> idx;
 vector<List> adj;
 int rep[64];
 int find(int x){while(rep[x]!=x)x=rep[x];return x;}
 void grow(int start,int need,W t){
    if(need==0){idx[t]=int(trees.size());trees.push_back(t);return;}
    for(int i=start;i<=m-need;i++){
        int x=find(E[i].first),y=find(E[i].second);
        if(x==y)continue;
        rep[x]=y;grow(i+1,need-1,t|bit(i));rep[x]=x;
    }
 }
 Graph(int N,const vector<Edge>&edges):n(N),m(int(edges.size())),root(N-1),E(edges){
    check(n>=2&&n<=m+1&&m<63&&m-n+1<=6,"size");
    for(int i=0;i<n;i++)rep[i]=i;
    for(auto [a,b]:E)check(a!=b&&min(a,b)>=0&&max(a,b)<n,"edge");
    grow(0,n-1,0);check(!trees.empty(),"disconnected");
    adj.resize(trees.size());
    for(int i=0;i<(int)trees.size();i++){
        W t=trees[i];
        for(W h=(bit(m)-1)^t;h;h&=h-1){
            int e=first(h);auto [x,y]=E[e];
            for(W q=t&(bit(e)-1);q;q&=q-1){
                int f=first(q);auto [z,w]=E[f];
                if(!((x!=root&&(x==z||x==w))||(y!=root&&(y==z||y==w))))continue;
                auto it=idx.find(t^bit(e)^bit(f));
                if(it==idx.end())continue;
                int j=it->second;
                adj[i].add(j);adj[j].add(i);
            }
        }
    }
 }
};
struct Search{
 const Graph&G;
 int N,src,dst;
 vector<List>A;
 vector<int> deg,path;vector<unsigned char>used;
 uint32_t rng;
 long long fuel,steps=0;
 int ones=0,which=0;
 bool possible;
 Search(const Graph&g,W x,W y,W px,W py):G(g),N(g.trees.size()),src(g.idx.at(x)),dst(g.idx.at(y)),
  A(g.adj),deg(N),path(N),used(N){
    for(int i=0;i<N;i++){
        List& r=A[i];
        int j=0;
        for(int z=0;z<r.n;z++){
            int v=r.a[z];
            if((i==src&&(g.trees[v]&px))||(v==src&&(g.trees[i]&px))||
               (i==dst&&(g.trees[v]&py))||(v==dst&&(g.trees[i]&py)))continue;
            r.a[j++]=v;
        }
        r.n=j;
    }
    possible=true;
    for(int i=0;i<N;i++){
        if(A[i].n<2-(i==src||i==dst)){possible=false;break;}
    }
 }
 bool dfs(int x,int pos){
    if(--fuel<0)return false;
    path[pos]=x;
    if(pos==N-1)return x==dst;
    int old_ones=ones,old_which=which;
    if(pos&&deg[x]==1){ones--;which^=x;}
    used[x]=1;
    int len=0,opts[14],vals[14]; bool bad=false;
    const List&r=A[x];
    for(int k=0;k<r.n;k++){
        int v=r.a[k];if(used[v])continue;
        --deg[v];
        if(deg[v]==0&&pos!=N-2)bad=true;
        if(v==dst){if(pos==N-2){path[pos+1]=dst;return true;}continue;}
        if(deg[v]==1){ones++;which^=v;}
        opts[len++]=v;
    }
    if(!bad&&ones<=1){
        if(ones==1){
            for(int i=0;i<len;i++)if(opts[i]==which){
                if(dfs(which,pos+1))return true;
                break;
            }
        }else{
            for(int i=0;i<len;i++){
                int v=opts[i],val=deg[v]*256+int(nextrand(rng)&255);
                int j=i;
                for(;j>0&&val<vals[j-1];j--){opts[j]=opts[j-1];vals[j]=vals[j-1];}
                vals[j]=val;opts[j]=v;
            }
            for(int i=0;i<len&&fuel>0;i++)if(dfs(opts[i],pos+1))return true;
        }
    }
    for(int k=0;k<r.n;k++)if(!used[r.a[k]])deg[r.a[k]]++;
    used[x]=0;ones=old_ones;which=old_which;
    return false;
 }
 bool solve(int rounds,uint32_t seed){
    if(!possible)return false;
    rng=seed|1u;
    for(int j=0;j<rounds;j++){
        ones=which=0;fill(used.begin(),used.end(),0);
        for(int v=0;v<N;v++)deg[v]=A[v].n;
        auto cap=1LL*N*(j<10?3:j<30?10:40)+50;
        fuel=cap;
        bool ok=dfs(src,0);
        steps+=cap-fuel;
        if(ok)return true;
    }
    return false;
 }
};


struct Built{
  int n;
  vector<Edge>E;
};
int64_t kirchhoff(const Built& b){
    using I=__int128;
    I A[64][64]; int r=b.n-1;
    for(int i=0;i<=r;i++)for(int j=0;j<=r;j++)A[i][j]=0;
    for(auto [x,y]:b.E){
        A[x][x]++;A[y][y]++;A[x][y]--;A[y][x]--;
    }
    I den=1;
    for(int i=0;i<r-1;i++){
        I a=A[i][i];check(a>0,"singular minor");
        for(int j=i+1;j<r;j++)for(int k=i+1;k<r;k++){
            I x=A[j][k]*a-A[j][i]*A[i][k];
            check(x%den==0,"inexact division");A[j][k]=x/den;
        }
        den=a;
    }
    check(A[r-1][r-1]>0&&A[r-1][r-1]<(I(1)<<62),"determinant");
    return (int64_t)A[r-1][r-1];
}
void verify_tree(const Built&b,W t){
    int component[64];
    for(int i=0;i<b.n;i++)component[i]=i;
    check((t>>b.E.size())==0&&__builtin_popcountll(t)==b.n-1,"mask size");
    for(;t;t&=t-1){
        auto [x,y]=b.E[first(t)];
        int p=component[x],q=component[y];
        check(p!=q,"cycle in tree");
        for(int i=0;i<b.n;i++)if(component[i]==q)component[i]=p;
    }
}
W digest=1469598103934665603ULL;
void mix(W v){digest=(digest^v)*1099511628211ULL;}

struct Kernel{
 int id,n,p,q,mask,expected;vector<Edge>E;vector<string> syms;
 bool load(istream& f){
  int g; string code;
  if(!(f>>id>>n>>p>>q>>code>>mask>>expected>>g))return false;
  E.clear();syms.resize(g);
  for(auto& s:syms) f>>s;
  for(size_t i=0;i<code.size();i+=2)E.emplace_back(code[i]-'0',code[i+1]-'0');
  check(n>=2&&n<=6&&(E.size()==size_t(n)||E.size()==size_t(n+1))&&p!=q&&g>=1,"kernel");
  return true;
 }
};
struct Counts{
 long long raw=0,reps=0,graphs=0,paths=0,states=0,demand=0,miss=0,calls=0;
 int mx=0;
 void report(int key,const Kernel&k){
  cerr<<key<<" K"<<k.id<<" "<<k.p<<k.q<<" raw "<<raw<<" reps "<<reps<<" graphs "<<graphs<<" paths "<<paths<<" states "<<states<<" max "<<mx<<" demand "<<demand<<" refined "<<miss<<" calls "<<calls<<" checksum "<<hex<<digest<<dec<<endl;
 }
} totals;
inline int pop(W x){return __builtin_popcountll(x);}
struct Arm{
 int len,idx;
 int code()const{return len*4+idx+1;}
};
using Config=vector<Arm>;
void gather(const Kernel& k,map<int,vector<Config>>& groups){
 int m=k.E.size(),n=k.n;
 long long old=totals.raw;
 for(int mask=0;mask<(1<<m);mask++){
   if(pop(mask)!=m-n+1)continue;
   int r[8];for(int i=0;i<n;i++)r[i]=i;
   for(int i=0;i<m;i++)if(!(mask&bit(i))){
     auto [u,v]=k.E[i];int x=r[u],y=r[v];
     for(int j=0;j<n;j++)if(r[j]==x)r[j]=y;
   }
   if(!all_of(r,r+n,[&](int u){return u==r[0];}))continue;
   Config C(m);
   function<void(int,int)> rec=[&](int j,int b){
      if(j==m){
        totals.raw++;
        groups[b].push_back(C);totals.reps++;
        return;
      }
      if(mask&bit(j)){
        for(Arm a:vector<Arm>{{1,0},{2,0},{2,1},{3,1}}){
          C[j]=a;rec(j+1,b*4+a.len);
        }
      }else for(int t=1;t<=2;t++){
          C[j]={t,-1};rec(j+1,b*4+t);
      }
   };
   rec(0,0);
 }
 check(totals.raw-old==k.expected,"start count");
}
struct Candidate{W tree;int score,mask;};
bool validate(const Built&b,const Graph&g,const vector<int>&path,W U,W V,bool protect=true){
 int N=path.size();
 if(N!=int(g.trees.size())||g.trees[path[0]]!=U||g.trees[path.back()]!=V)return false;
 int m=b.E.size();
 W ordinary=bit(m-2)-1;
 if(protect&&((g.trees[path[1]]&ordinary&~U)||(g.trees[path[N-2]]&ordinary&~V)))return false;
 vector<unsigned char> seen(N,0);
 W prev=0;
 for(int s:path){
   if(s<0||s>=N||seen[s])return false;
   seen[s]=1;
   W t=g.trees[s];mix(t);
   if(prev){
     W diff=t^prev;
     if(pop(diff)!=2)return false;
     auto [u,v]=b.E[first(diff)];auto [x,y]=b.E[first(diff&(diff-1))];
     if(!((u!=b.n-1&&(u==x||u==y))||(v!=b.n-1&&(v==x||v==y))))return false;
   }
   prev=t;
 }
 return true;
}

struct ArmDetail {int len,gap,pos;};
long long baseChecked=0,baseStates=0,baseMiss=0;
int maxBase=0;
void check_fine(const Kernel& k,int key,const vector<ArmDetail>& a,int mode){
   Built b;b.n=k.n;
   int marked=(mode>=1&&mode<=k.n)?mode-1:-1;
   W gaps=0;
   for(int i=0;i<int(a.size());i++){
     auto [u,v]=k.E[i];
     for(int j=0;j<a[i].len;j++){
       int w=j+1==a[i].len?v:b.n++;
       if(j==a[i].gap) gaps|=bit(b.E.size());
       if(j+1==a[i].pos){check(marked==-1&&j+1<a[i].len);marked=w;}
       b.E.emplace_back(u,w);
       u=w;
     }
   }
   check((marked==-1)==(mode==0));
   int mm=b.E.size();
   W U=(bit(mm+1)-1)^gaps;
   b.E.emplace_back(k.p,b.n);b.E.emplace_back(k.q,b.n);b.n++;
   Graph G(b.n,b.E);int N=G.trees.size();
   check(kirchhoff(b)==N,"refined determinant");
   vector<W> order=G.trees;sort(order.begin(),order.end());
   check(adjacent_find(order.begin(),order.end())==order.end(),"refined duplicate");
   for(W t:order)verify_tree(b,t);
   baseChecked++;maxBase=max(maxBase,N);
   for(W V:order){
      if(V&bit(mm))continue;
      int deg=0;
      for(int j=0;j<mm;j++)if(V&bit(j)){
         auto [x,y]=b.E[j];if(x==marked||y==marked)deg++;
      }
      if(marked>=0&&deg!=1)continue;
      Search s(G,U,V,0,0);
      if(s.solve(80,uint32_t(U*100003ULL+V*1063ULL+51))){
          mix(key);mix(N);mix(mode);mix(marked+1);mix(U);
          for(auto [u,v]:b.E)mix(64*u+v);
          check(validate(b,G,s.path,U,V,false),"refined witness");
          cout<<key<<" "<<mode;
          for(auto x:a) cout<<" "<<x.len<<" "<<x.gap<<" "<<x.pos;
          for(int i:s.path)cout<<" "<<G.trees[i];
          cout<<"\n";
          baseStates+=N;
          return;
      }
   }
   if(baseMiss<30){
     cerr<<"refinement miss "<<key<<":";
     for(auto arm:a)cerr<<" "<<arm.len<<"/"<<arm.gap<<"/"<<arm.pos;
     cerr<<" mode "<<mode<<endl;
   }
   baseMiss++;
}
void refine(const Kernel& k,int key,const Config&C,int mode){
   int m=k.E.size();
   vector<vector<ArmDetail>> arms(m);
   for(int i=0;i<m;i++){
      auto [u,v]=k.E[i];
      for(int l=1;l<=11;l++)for(int g=-1;g<l;g++){
         int pos=g<0?-1:g%2;
         int len=max(1,pos+1);
         if((len^l)&1)len++;
         if(pos!=C[i].idx||len!=C[i].len)continue;
         bool internal=mode==1+k.n+i;
         for(int z=internal?1:0;z<(internal?l:1);z++){
            int run=0,mx=0;
            for(int j=0;j<l;j++){
              if(j==g||(mode==1+u&&j==0)||(mode==1+v&&j==l-1)
                    ||(z>0&&(j==z-1||j==z)))run=0;
              else mx=max(mx,++run);
            }
            if(mx<=2)arms[i].push_back({l,g,z});
         }
      }
      check(!arms[i].empty(),"empty set");
   }
   vector<ArmDetail>a(m);
   function<void(int)> rec=[&](int j){
     if(j==m){check_fine(k,key,a,mode);return;}
     for(auto b:arms[j]){a[j]=b;rec(j+1);}
   };
   rec(0);
}

void block(const Kernel& k,const vector<Config>& group,int key){
 int m=k.E.size(),n=k.n;
 Built b;b.n=n;
 int base[12];W arm[12]={},at[8]={};
 for(int i=0;i<m;i++){
   base[i]=b.E.size();auto [u,v]=k.E[i];
   for(int j=0;j<group[0][i].len;j++){
      int y=j+1==group[0][i].len?v:b.n++;
      arm[i]|=bit(b.E.size());
      if(u<n)at[u]|=bit(b.E.size());
      if(y<n)at[y]|=bit(b.E.size());
      b.E.emplace_back(u,y);
      u=y;
   }
 }
 int mm=b.E.size();W ordinary=bit(mm)-1;
 b.E.emplace_back(k.p,b.n);b.E.emplace_back(k.q,b.n);b.n++;
 Graph G(b.n,b.E);int N=G.trees.size();
 check(kirchhoff(b)==N,"determinant");
 totals.mx=max(totals.mx,N);totals.graphs++;
 vector<W> order=G.trees;sort(order.begin(),order.end());
 check(adjacent_find(order.begin(),order.end())==order.end(),"duplicate");
 vector<pair<W,int>> targets;
 for(W t:order){
   verify_tree(b,t);
   if(t&bit(mm))continue;
   int mask=1;
   for(int x=0;x<n;x++)if(pop(t&at[x])==1)mask|=2<<x;
   targets.emplace_back(t,mask);
 }
 mix(key);mix(N);
 for(auto [u,v]:b.E)mix(64*u+v);
 for(auto &C:group){
   W U=ordinary|bit(mm);
   int allowed=k.mask;
   W req[12];
   for(int i=0;i<m;i++){
     check(C[i].len==group[0][i].len);
     if(C[i].idx>=0){req[i]=bit(base[i]+C[i].idx);U^=req[i];}
     else req[i]=arm[i];
   }
   vector<Candidate> cand;
   for(auto [V,mask]:targets){
      for(int i=0;i<m;i++)if((~V)&req[i])mask|=2<<(n+i);
      cand.push_back({V,0,mask});
   }
   totals.demand+=pop(allowed);mix(U);
   int level=0;
   while(allowed && level<2){
     int best=-1,score=0;
     for(int j=0;j<(int)cand.size();j++){
        Candidate& c=cand[j];
        if(c.score>level)continue;
        int gain=pop(c.mask&allowed);
        if(gain>score){score=gain;best=j;}
     }
     if(best<0){level++;continue;}
     Candidate& c=cand[best];c.score++;
     W V=c.tree;
     Search s(G,U,V,ordinary&~U,ordinary&~V);
     if(s.solve(level==0?8:150,uint32_t(U*100003ULL+V*1063ULL+9+level*17))){
        check(validate(b,G,s.path,U,V),"path verification");
        int cover=1;
        for(int v=0;v<n;v++){
          int cnt=0;for(int z=0;z<mm;z++){
             auto [x,y]=b.E[z];
             if((x==v||y==v)&&(V&bit(z)))cnt++;
          }
          if(cnt==1)cover|=2<<v;
        }
        for(int i=0;i<m;i++)for(int j=0;j<C[i].len;j++)
          if((C[i].idx<0||C[i].idx==j)&&!(V&bit(base[i]+j))) cover|=2<<(n+i);
        check(cover==c.mask&&bool(cover&allowed),"endpoint cover");
        cout<<key<<" -1";
        for(auto x:C)cout<<" "<<x.len<<" "<<x.idx<<" 0";
        for(int i:s.path)cout<<" "<<G.trees[i];
        cout<<"\n";
        allowed&=~cover;
        totals.paths++;totals.states+=N;
     }
     totals.calls+=s.steps;
   }
   if(allowed){
     if(totals.miss<30){
       cerr<<"refining "<<key<<":";
       for(auto a:C)cerr<<" "<<a.len<<"/"<<a.idx;
       cerr<<" mask "<<allowed<<endl;
     }
     totals.miss+=pop(allowed);
     for(int s=allowed;s;s&=s-1)refine(k,key,C,first(s));
   }
 }
}
int main(){
 istringstream f(R"D(
0 2 0 1 0101 25 16 1 01
1 2 0 1 010101 57 96 1 01
2 3 0 1 01020212 249 320 1 012
2 3 1 0 01020212 249 320 1 012
3 3 1 2 01010202 241 256 1 012
4 4 0 1 0102132323 1017 896 1 0123
5 4 0 2 0101132323 865 512 1 0123
6 4 0 1 0203121323 1017 1024 1 0123
)D");
 Kernel k;int row=0;

 while(k.load(f)){
    int key=row++;

    map<int,vector<Config>> groups;
    gather(k,groups);
    for(auto& it:groups)block(k,it.second,key);
    totals.report(key,k);
 }
 cerr<<"refinement checks "<<baseChecked<<" states "<<baseStates<<" max "<<maxBase<<" failures "<<baseMiss<<" checksum "<<hex<<digest<<dec<<endl;
 check(row==8&&baseMiss==0,"incomplete");
 cerr<<"certified paths "<<totals.paths+baseChecked<<" states "<<totals.states+baseStates<<" pivots "<<totals.states+baseStates-totals.paths-baseChecked<<" failures 0"<<endl;
}




