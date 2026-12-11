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
int main(){Input x;int E;if(!(cin>>x.n>>x.d>>E)||x.n<2||x.d<1||E<1)return 1;
 x.p.resize(x.n);for(int&i:x.p)if(!(cin>>i)||i<0||i>E)return 1;if(x.p.front()!=0||x.p.back()!=E||!is_sorted(x.p.begin(),x.p.end()))return 1;
 x.a.resize(E);for(int&i:x.a)if(!(cin>>i)||i<0||i>=x.d)return 1;
 for(int count:{1000,10000,100000})for(int local:{0,1}){
 mt19937 g(251211+count+local);vector<Q>q(count);
 for(int i=0;i<count;i++){int l=g()%(x.n-1),r=local?min(x.n-1,l+1+int(g()%32)):l+1+g()%(x.n-l-1);q[i]={l,r,i};}
 vector<int>ref(count),out(count);bitset(x,q,ref);mo(x,q,out);if(out!=ref)return 2;for(int T:{2,4,8,16}){sweep(x,q,out,T);if(out!=ref){cerr<<"mismatch T="<<T<<endl;return 3;}}
 for(int i=0;i<min(count,256);i++){vector<uint8_t>v(x.d);int s=0;for(int t=x.p[q[i].l];t<x.p[q[i].r];t++){auto&z=v[x.a[t]];s+=z?-1:1;z^=1;}if(s!=ref[i])return 4;}
 vector<vector<double>>ts(6);for(int b=0;b<5;b++)for(int a=0;a<6;a++){int m=(b+a)%6;auto t=chrono::steady_clock::now();if(m==0)bitset(x,q,out);else if(m==1)mo(x,q,out);else sweep(x,q,out,1<<(m-1));asm volatile(""::"g"(out.data()):"memory");ts[m].push_back(chrono::duration<double,milli>(chrono::steady_clock::now()-t).count());}
 vector<int> f(x.d);for(int k:x.a)f[k]++;
 cout<<"{\"versions\":"<<x.n<<",\"features\":"<<x.d<<",\"events\":"<<E<<",\"queries\":"<<count<<",\"local\":"<<(local?"true":"false")<<",\"bitset_ms\":";
 for(auto&t:ts)sort(t.begin(),t.end());cout<<ts[0][2]<<",\"mo_ms\":"<<ts[1][2]<<",\"sweep\":[";for(int m=2;m<6;m++){int T=1<<(m-1),h=0;int64_t pairs=0;for(int k:f)if(k>T)h++;else pairs+=int64_t(k)*(k-1)/2;if(m>2)cout<<",";cout<<"{\"T\":"<<T<<",\"heavy\":"<<h<<",\"light_pairs\":"<<pairs<<",\"ms\":"<<ts[m][2]<<"}";}cout<<"],\"equal\":true}"<<endl;
 }
}