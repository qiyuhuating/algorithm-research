#include <cstdlib>
#include <new>
#include <malloc.h>
#include <cstddef>
static bool tracking=false;
static size_t live=0,peak=0;
void* operator new(size_t n){void*p=std::malloc(n?n:1);if(!p)throw std::bad_alloc();if(tracking){live+=malloc_usable_size(p);if(live>peak)peak=live;}return p;}
void operator delete(void*p) noexcept{if(p){if(tracking)live-=malloc_usable_size(p);std::free(p);}}
void operator delete(void*p,size_t) noexcept{::operator delete(p);}
void* operator new[](size_t n){return ::operator new(n);}
void operator delete[](void*p) noexcept{::operator delete(p);}
void operator delete[](void*p,size_t) noexcept{::operator delete(p);}
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
#include <immintrin.h>
using namespace std;
using U=uint64_t;
struct Q{int l,r,id;};
struct Input{int n,d;vector<int> a,p;};
struct Fenwick{vector<int> v;Fenwick(int n):v(n+1){} void add(int i,int x){for(;i<(int)v.size();i+=i&-i)v[i]+=x;} int sum(int i){int s=0;for(;i;i-=i&-i)s+=v[i];return s;}};
struct Bits{int w;vector<U> a;};
Bits makebits(const Input&x,const vector<int>&id,int k){
 int w=(k+63)/64;Bits b{w,vector<U>(size_t(x.n)*w)};
 if(!w)return b;
 for(int i=1;i<x.n;i++){auto p=b.a.data()+size_t(i)*w;copy_n(p-w,w,p);for(int t=x.p[i-1];t<x.p[i];t++){int z=id[x.a[t]];if(z>=0)p[z/64]^=U(1)<<(z%64);}}
 return b;
}
int popdist(const Bits& b,int l,int r){
 if(!b.w)return 0;auto p=b.a.data()+size_t(l)*b.w,q=b.a.data()+size_t(r)*b.w;int j=0;U z=0;
 if(b.w>=8){__m512i s=_mm512_setzero_si512();for(;j+8<=b.w;j+=8)s=_mm512_add_epi64(s,_mm512_popcnt_epi64(_mm512_xor_si512(_mm512_loadu_si512(p+j),_mm512_loadu_si512(q+j))));z=_mm512_reduce_add_epi64(s);}
 for(;j<b.w;j++)z+=__builtin_popcountll(p[j]^q[j]);return z;
}
void bitset(const Input&x,const vector<Q>&qs,vector<int>&o){
 vector<int>id(x.d);for(int i=0;i<x.d;i++)id[i]=i;auto b=makebits(x,id,x.d);
 for(auto q:qs)o[q.id]=popdist(b,q.l,q.r);
}
void mo(const Input&x,const vector<Q>&qs,vector<int>&o){
 auto q=qs;int B=max(1,int(x.a.size()/sqrt(double(q.size()))));
 sort(q.begin(),q.end(),[&](Q a,Q b){int i=x.p[a.l]/B,j=x.p[b.l]/B;if(i!=j)return i<j;return i&1?x.p[a.r]>x.p[b.r]:x.p[a.r]<x.p[b.r];});
 vector<uint8_t>v(x.d);int ans=0,l=0,r=0;
 auto flip=[&](int i){auto &t=v[x.a[i]];ans+=t?-1:1;t^=1;};
 for(auto a:q){int L=x.p[a.l],R=x.p[a.r];while(l>L)flip(--l);while(r<R)flip(r++);while(l<L)flip(l++);while(r>R)flip(--r);o[a.id]=ans;}
}
void sweep(const Input&x,const vector<Q>&qs,vector<int>&o,int T){
 vector<int>f(x.d),id(x.d,-1);for(int k:x.a)f[k]++;int h=0;for(int k=0;k<x.d;k++)if(f[k]>T)id[k]=h++;
 auto b=makebits(x,id,h);
 vector<int>pref(x.a.size()+1);for(int i=0;i<(int)x.a.size();i++)pref[i+1]=pref[i]+(id[x.a[i]]<0);
 vector<vector<Q>> by(x.n);for(auto q:qs)by[q.r].push_back(q);
 vector<vector<int>> seen(x.d);Fenwick ft(x.a.size());int total=0;
 for(int r=0;r<x.n;r++){
  if(r)for(int t=x.p[r-1];t<x.p[r];t++){
   int k=x.a[t];if(id[k]>=0)continue;auto &v=seen[k];int s=1;
   for(auto i=v.rbegin();i!=v.rend();++i){ft.add(*i,s);total+=s;s=-s;}
   if(f[k]>1)v.push_back(t+1);
  }
  for(auto q:by[r]){int l=x.p[q.l],rr=x.p[r];o[q.id]=pref[rr]-pref[l]-2*(total-ft.sum(l))+popdist(b,q.l,r);}
 }
}

void checkpoint(const Input&x,const vector<Q>&qs,vector<int>&o,size_t budget){
 int w=(x.d+63)/64;
 size_t maxrows=max<size_t>(1,budget/(size_t(w)*8));
 int stride=maxrows>=size_t(x.n)?1:int((x.n-1)/maxrows+1);
 int rows=1+(x.n-1)/stride;
 vector<U> b(size_t(rows)*w),cur(w);
 for(int i=1;i<x.n;i++){
  for(int t=x.p[i-1];t<x.p[i];t++){int k=x.a[t];cur[k/64]^=U(1)<<(k%64);}
  if(i%stride==0)copy(cur.begin(),cur.end(),b.begin()+size_t(i/stride)*w);
 }
 for(auto q:qs){
  int L=q.l/stride,R=q.r/stride;auto a=b.data()+size_t(L)*w,c=b.data()+size_t(R)*w;
  int j=0;U dist=0;
  if(w>=8){__m512i s=_mm512_setzero_si512();for(;j+8<=w;j+=8){auto z=_mm512_xor_si512(_mm512_loadu_si512(a+j),_mm512_loadu_si512(c+j));_mm512_storeu_si512(cur.data()+j,z);s=_mm512_add_epi64(s,_mm512_popcnt_epi64(z));}dist=_mm512_reduce_add_epi64(s);}
  for(;j<w;j++){cur[j]=a[j]^c[j];dist+=__builtin_popcountll(cur[j]);}
  auto flip=[&](int i){int k=x.a[i];auto&u=cur[k/64];U mask=U(1)<<(k%64);dist+=(u&mask)?-1:1;u^=mask;};
  for(int t=x.p[L*stride];t<x.p[q.l];t++)flip(t);
  for(int t=x.p[R*stride];t<x.p[q.r];t++)flip(t);
  o[q.id]=int(dist);
 }
}
void scan(const Input&x,const vector<Q>&qs,vector<int>&o){
 vector<uint32_t>v(x.d);uint32_t tag=0;
 for(auto q:qs){tag+=2;int ans=0;for(int t=x.p[q.l];t<x.p[q.r];t++){auto&z=v[x.a[t]];if((z&~1u)!=tag)z=tag;ans+=(z&1)?-1:1;z^=1;}o[q.id]=ans;}
}
template<class F> pair<double,size_t> measure(F fn,vector<int>&o,const vector<int>&ref){
 live=peak=0;tracking=true;fn();tracking=false;if(live!=0||o!=ref)throw runtime_error("memory accounting or correctness mismatch");size_t bytes=peak;
 vector<double>ts;for(int i=0;i<5;i++){auto t=chrono::steady_clock::now();fn();asm volatile(""::"g"(o.data()):"memory");ts.push_back(chrono::duration<double,milli>(chrono::steady_clock::now()-t).count());}
 sort(ts.begin(),ts.end());return {ts[2],bytes};
}
int main(){Input x;int E;if(!(cin>>x.n>>x.d>>E)||x.n<2||x.d<1||E<1)return 1;x.p.resize(x.n);for(int&i:x.p)if(!(cin>>i)||i<0||i>E)return 1;if(x.p.front()!=0||x.p.back()!=E||!is_sorted(x.p.begin(),x.p.end()))return 1;x.a.resize(E);for(int&i:x.a)if(!(cin>>i)||i<0||i>=x.d)return 1;
 vector<int>f(x.d);for(int k:x.a)f[k]++;int maxf=*max_element(f.begin(),f.end());
 for(int local:{0,1}){
 int count=100000;mt19937 g(251211+count+local);vector<Q>q(count);
 for(int i=0;i<count;i++){int l=g()%(x.n-1),r=local?min(x.n-1,l+1+int(g()%32)):l+1+g()%(x.n-l-1);q[i]={l,r,i};}
 vector<int>ref(count),o(count);bitset(x,q,ref);
 auto base=measure([&]{bitset(x,q,o);},o,ref);auto m=measure([&]{mo(x,q,o);},o,ref);
 cout<<"{\"local\":"<<(local?"true":"false")<<",\"queries\":"<<count<<",\"full_ms\":"<<base.first<<",\"full_heap_bytes\":"<<base.second<<",\"mo_ms\":"<<m.first<<",\"mo_heap_bytes\":"<<m.second;
 if(local){auto s=measure([&]{scan(x,q,o);},o,ref);cout<<",\"scan_ms\":"<<s.first<<",\"scan_heap_bytes\":"<<s.second;}
 cout<<",\"budgets\":[";
 for(int budget:{65536,262144,1048576}){int T=1,h=x.d;while(T<=maxf){h=count_if(f.begin(),f.end(),[&](int v){return v>T;});if(size_t(x.n)*((h+63)/64)*8<=size_t(budget))break;T++;}
 auto c=measure([&]{checkpoint(x,q,o,budget);},o,ref);auto s=measure([&]{sweep(x,q,o,T);},o,ref);
 if(budget!=65536)cout<<",";cout<<"{\"bitmap_budget\":"<<budget<<",\"T\":"<<T<<",\"heavy\":"<<h<<",\"heavy_bitmap_bytes\":"<<size_t(x.n)*((h+63)/64)*8<<",\"checkpoint_ms\":"<<c.first<<",\"checkpoint_heap_bytes\":"<<c.second<<",\"sweep_ms\":"<<s.first<<",\"sweep_heap_bytes\":"<<s.second<<"}";
 }cout<<"],\"equal\":true}"<<endl;
 }
}
