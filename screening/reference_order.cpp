#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <stdexcept>
using namespace std;using I=uint32_t;using U=uint64_t;using C=chrono::steady_clock;
using Adj=vector<vector<I>>;
struct Graph{Adj full,fwd;vector<I>order;};
Graph make_graph(I n,vector<pair<I,I>>&e){
 for(auto&[a,b]:e)if(a>b)swap(a,b);
 sort(e.begin(),e.end());e.erase(unique(e.begin(),e.end()),e.end());
 Graph g{Adj(n),Adj(n),vector<I>(n)};iota(g.order.begin(),g.order.end(),0);
 for(auto [a,b]:e)if(a!=b){g.full[a].push_back(b);g.full[b].push_back(a);}
 for(auto&v:g.full)sort(v.begin(),v.end());
 vector<I>rank(n);sort(g.order.begin(),g.order.end(),[&](I a,I b){return pair(g.full[a].size(),a)<pair(g.full[b].size(),b);});
 for(I i=0;i<n;i++)rank[g.order[i]]=i;
 for(auto[a,b]:e)if(a!=b){if(rank[a]>rank[b])swap(a,b);g.fwd[a].push_back(b);}
 for(auto&v:g.fwd)sort(v.begin(),v.end());return g;
}
U intersection(const vector<I>&a,const vector<I>&b){
 if(a.size()>b.size())return intersection(b,a);
 if(a.empty())return 0;
 if(b.size()/a.size()>=8){U s=0;for(I x:a)s+=binary_search(b.begin(),b.end(),x);return s;}
 size_t i=0,j=0;U s=0;while(i<a.size()&&j<b.size()){I x=a[i],y=b[j];if(x<y)i++;else if(y<x)j++;else{s++;i++;j++;}}return s;
}
struct Stats{U work=0,rows=0,flips=0,compare=0;};
U forward(const Graph&g,vector<U>&out){U ans=0;for(I u=0;u<g.fwd.size();u++){U s=0;for(I v:g.fwd[u])s+=intersection(g.fwd[u],g.fwd[v]);out[u]=s;ans+=s;}return ans;}
U mark(const Graph&g,vector<U>&out){vector<uint8_t>in(g.fwd.size());U ans=0;for(I u=0;u<g.fwd.size();u++){auto& a=g.fwd[u];for(I x:a)in[x]=1;U s=0;for(I x:a)for(I y:g.fwd[x])s+=in[y];for(I x:a)in[x]=0;out[u]=s;ans+=s;}return ans;}
U cost(const vector<I>&a,const Adj&f){U z=0;for(I x:a)z+=f[x].size();return z;}
U hybrid(const Graph&g,vector<U>&out,Stats&stat){
 vector<uint8_t>in(g.fwd.size());vector<I>rem,add;U total=0,last=0;const vector<I>*prev=nullptr;
 for(I u=0;u<g.fwd.size();u++){
  auto&a=g.fwd[u];U base=cost(a,g.fwd);stat.compare+=a.size()+(prev?prev->size():0);
  rem.clear();add.clear();
  if(prev){size_t i=0,j=0;while(i<prev->size()||j<a.size()){
   if(j==a.size()||(i<prev->size()&&(*prev)[i]<a[j]))rem.push_back((*prev)[i++]);
   else if(i==prev->size()||a[j]<(*prev)[i])add.push_back(a[j++]);
   else{i++;j++;}
  }}else add.assign(a.begin(),a.end());
  U delta=cost(rem,g.full)+cost(add,g.full);
  if(delta<base){
   for(I x:rem){for(I y:g.full[x])last-=in[y];in[x]=0;}
   for(I x:add){for(I y:g.full[x])last+=in[y];in[x]=1;}
   stat.rows++;stat.flips+=rem.size()+add.size();stat.work+=delta;
  }else{
   for(I x:rem)in[x]=0;for(I x:add)in[x]=1;last=0;
   for(I x:a)for(I y:g.fwd[x])last+=in[y];stat.work+=base;
  }
  out[u]=last;total+=last;prev=&a;
 }
 return total;
}

U sorted_hybrid(const Graph&g,vector<U>&out,Stats&stat,bool exact_only){
 vector<I>order(g.fwd.size());iota(order.begin(),order.end(),0);
 sort(order.begin(),order.end(),[&](I a,I b){return g.fwd[a]<g.fwd[b];});
 vector<uint8_t>in(g.fwd.size());vector<I>rem,add;U total=0,last=0;const vector<I>*prev=nullptr;
 for(I u:order){const auto&a=g.fwd[u];if(prev&&a==*prev){stat.rows++;out[u]=last;total+=last;continue;}
  U base=cost(a,g.fwd);stat.compare+=a.size()+(prev?prev->size():0);rem.clear();add.clear();
  if(prev){size_t i=0,j=0;while(i<prev->size()||j<a.size()){
   if(j==a.size()||(i<prev->size()&&(*prev)[i]<a[j]))rem.push_back((*prev)[i++]);
   else if(i==prev->size()||a[j]<(*prev)[i])add.push_back(a[j++]);else{i++;j++;}
  }}else add.assign(a.begin(),a.end());
  U delta=cost(rem,g.full)+cost(add,g.full);
  if(!exact_only&&delta<base){for(I x:rem){for(I y:g.full[x])last-=in[y];in[x]=0;}
   for(I x:add){for(I y:g.full[x])last+=in[y];in[x]=1;}stat.rows++;stat.flips+=rem.size()+add.size();stat.work+=delta;
  }else{for(I x:rem)in[x]=0;for(I x:add)in[x]=1;last=0;for(I x:a)for(I y:g.fwd[x])last+=in[y];stat.work+=base;}
  out[u]=last;total+=last;prev=&a;
 }return total;
}

template<class F>double bench(F fn,vector<U>&out){vector<double>times;for(int i=0;i<5;i++){auto t=C::now();fn();asm volatile(""::"g"(out.data()):"memory");times.push_back(chrono::duration<double,milli>(C::now()-t).count());}sort(times.begin(),times.end());return times[2];}
int main(){I n;size_t m;if(!(cin>>n>>m)||!n)return 1;vector<pair<I,I>>e;e.reserve(m);for(size_t i=0;i<m;i++){I a,b;if(!(cin>>a>>b)||a>=n||b>=n)return 1;if(a!=b)e.emplace_back(a,b);}
 auto t=C::now();auto g=make_graph(n,e);double build=chrono::duration<double,milli>(C::now()-t).count();U edges=e.size(),work=0;for(auto&a:g.fwd)work+=cost(a,g.fwd);
 vector<U>ref(n),out(n);U count=forward(g,ref);if(mark(g,out)!=count||out!=ref)return 2;Stats s;if(hybrid(g,out,s)!=count||out!=ref)return 3;
 Stats eq,near;if(sorted_hybrid(g,out,eq,true)!=count||out!=ref)return 4;if(sorted_hybrid(g,out,near,false)!=count||out!=ref)return 5;
 double b=bench([&]{mark(g,out);},out),c=bench([&]{Stats x;hybrid(g,out,x);},out),d=bench([&]{Stats x;sorted_hybrid(g,out,x,true);},out),h=bench([&]{Stats x;sorted_hybrid(g,out,x,false);},out);
 cout<<"{\"vertices\":"<<n<<",\"edges\":"<<edges<<",\"triangles\":"<<count<<",\"build_ms\":"<<build<<",\"mark_ms\":"<<b<<",\"id_delta_ms\":"<<c<<",\"sorted_exact_ms\":"<<d<<",\"sorted_delta_ms\":"<<h<<",\"mark_visits\":"<<work<<",\"id_delta_visits\":"<<s.work<<",\"sorted_exact_visits\":"<<eq.work<<",\"sorted_delta_visits\":"<<near.work<<",\"exact_reuse_rows\":"<<eq.rows<<",\"all_reuse_rows\":"<<near.rows<<",\"nonidentical_delta_flips\":"<<near.flips<<",\"all_vertex_counts_equal\":true}"<<endl;
}