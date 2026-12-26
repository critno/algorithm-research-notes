#include "dynamic_path_fixed_k_linear.hpp"
#include <iostream>
#include <random>
#include <numeric>

using W=DynamicPathMatchingLinear::W;
using D=DynamicPathMatchingLinear;
std::mt19937 rng(763183);
int ri(int l,int r){return l+int(rng()%(r-l+1));}

std::vector<W> matchDP(const std::vector<W>& w) {
    int n=(int)w.size()+1,k=n/2;
    std::vector<W> f(k+1,-D::INF),g=f;
    f[0]=g[0]=0;
    for(W x:w) {
        auto h=f;
        for(int j=1;j<=k;++j)if(g[j-1]>-D::INF)h[j]=std::max(h[j],g[j-1]+x);
        g=f;f=h;
    }
    return f;
}
std::vector<W> subDP(const std::vector<W>& a) {
    int n=(int)a.size();
    std::vector<W> f(n+1,-D::INF),g=f;
    f[0]=0;
    for(W x:a){
        auto h=f,z=g;std::fill(z.begin(),z.end(),-D::INF);
        for(int j=1;j<=n;++j){
            W m=std::max(f[j-1],g[j]);
            if(m>-D::INF)z[j]=m+x;
            h[j]=std::max(h[j],z[j]);
        }
        f=h;g=z;
    }
    return f;
}
W answer(const std::vector<W>& f,int k,D::Mode mode) {
    if(mode==D::Exact)return f[k];
    if(mode==D::AtMost)return *std::max_element(f.begin(),f.begin()+k+1);
    return *std::max_element(f.begin()+k,f.end());
}

int main(){
    long long checks=0,ac=0;
    for(int T=0;T<5000;++T){
        int n=ri(1,30),k=ri(0,n/2);
        std::vector<W>w(n-1);for(auto &x:w)x=ri(-50,50);
        D::Mode mode=D::Mode(ri(0,2));
        D d(w,k,mode);
        for(int j=0;j<=70;++j){
            auto f=matchDP(w);
            assert(d.value()==answer(f,k,mode));
            assert(d.value()==f[d.cardinality()]);
            // Independently check the stored matching and support.
            W score=0;int pre=-2;auto es=d.matchingEdges();
            assert((int)es.size()==d.cardinality());
            for(int e:es){assert(pre+1<e && d.selected(e));score+=w[e-1];pre=e;}
            assert(score==d.value());
            for(int i=0;i<(int)f.size();++i)
                assert((__int128)f[i]-(__int128)d.lambda*i<=
                       (__int128)d.value()-(__int128)d.lambda*d.cardinality());
            if(mode==D::AtMost)assert(d.lambda>=0 && (d.lambda==0 || d.cardinality()==k));
            if(mode==D::AtLeast)assert(d.lambda<=0 && (d.lambda==0 || d.cardinality()==k));
            ++checks;
            if(mode==D::Exact && ri(0,4)==0){k=ri(0,n/2);d.setExactTarget(k);}
            else if(n>1){int e=ri(1,n-1);W v=ri(-50,50);w[e-1]=v;d.setWeight(e,v);}
        }
    }
    for(int T=0;T<3000;++T){
        int n=ri(1,30),k=ri(0,n),mode=ri(0,1);
        std::vector<W>a(n);for(auto &x:a)x=ri(-50,50);
        DynamicDisjointSubarraysLinear d(a,k,mode);
        for(int j=0;j<=50;++j){
            auto f=subDP(a);
            assert(d.value()==answer(f,k,mode?D::AtMost:D::Exact));
            auto is=d.intervals();W score=0;int pre=0;
            assert(mode ? (int)is.size()<=k : (int)is.size()==k);
            for(auto [l,r]:is){assert(pre<l&&l<=r&&r<=n);pre=r;
                for(int i=l;i<=r;++i)score+=a[i-1];}
            assert(score==d.value());++ac;
            if(!mode && ri(0,4)==0){k=ri(0,n);d.setExactTarget(k);}
            else {int i=ri(1,n);W v=ri(-50,50);a[i-1]=v;d.set(i,v);}
        }
    }
    std::cout<<"matching dynamic checks "<<checks<<", array dynamic checks "<<ac<<"\n";
}
