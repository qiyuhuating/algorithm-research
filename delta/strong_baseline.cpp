#include <algorithm>
#include <immintrin.h>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>
using namespace std; using U=uint64_t; using V=uint32_t; using F=vector<int>; using G=vector<pair<F,V>>;
struct Input {int n; vector<F> f;};
size_t off(size_t i){return i*(i-1)/2;}
struct Hash {size_t operator()(const F&f)const noexcept{size_t h=1469598103934665603ULL;for(int v:f)h=(h^unsigned(v))*1099511628211ULL;return h;}};
G group(const Input&x,bool hashed){
 if(hashed){unordered_map<F,V,Hash> m;m.reserve(x.f.size());for(auto&f:x.f)m[f]++;return G(m.begin(),m.end());}
 map<F,V> m;for(auto&f:x.f)m[f]++;return G(m.begin(),m.end());
}
struct Bits {size_t words;vector<U> a;};
Bits build(const Input&x){size_t w=(x.f.size()+63)/64;vector<vector<size_t>> ev(x.n);for(size_t k=0;k<x.f.size();k++)for(int i:x.f[k])ev[i].push_back(k);
 Bits b{w,vector<U>(size_t(x.n)*w)};
 for(int i=1;i<x.n;i++){copy_n(b.a.data()+size_t(i-1)*w,w,b.a.data()+size_t(i)*w);for(size_t k:ev[i])b.a[size_t(i)*w+k/64]^=U(1)<<(k%64);}
 return b;}
void bits(const Input&x,const Bits&b,vector<V>&out,bool simd){size_t w=b.words;for(int i=1;i<x.n;i++)for(int j=0;j<i;j++){
 auto a=b.a.data()+size_t(i)*w;auto c=b.a.data()+size_t(j)*w;size_t k=0;U v=0;
 if(simd&&w>=8){__m512i s=_mm512_setzero_si512();for(;k+8<=w;k+=8){auto z=_mm512_xor_si512(_mm512_loadu_si512(a+k),_mm512_loadu_si512(c+k));s=_mm512_add_epi64(s,_mm512_popcnt_epi64(z));}v=_mm512_reduce_add_epi64(s);}
 for(;k<w;k++)v+=__builtin_popcountll(a[k]^c[k]);out[off(i)+j]=V(v);
}}
void add(const F&f,V w,vector<V>&o){for(size_t a=0;a<f.size();a++){size_t r=off(f[a]);o[r]+=a%2?-w:w;for(size_t b=0;b<a;b++)o[r+f[b]]+=(a%2==b%2?-2*w:2*w);}}
void finish(int n,vector<V>&o){for(int i=1;i<n;i++){auto r=off(i),p=off(i-1);V run=0;for(int j=0;j<i-1;j++){run+=o[r+j];o[r+j]=run+o[p+j];}o[r+i-1]+=run;}}
void delta(const Input&x,const G*g,vector<V>&o){fill(o.begin(),o.end(),0);if(g){for(auto&[f,w]:*g)add(f,w,o);}else{for(auto&f:x.f)add(f,1,o);}finish(x.n,o);}
int main(){Input x;int d;if(!(cin>>x.n>>d)||x.n<2||d<1)return 1;for(int k=0;k<d;k++){int c;if(!(cin>>c)||c<1||c>=x.n)return 1;F f(c);int last=0;for(int&i:f){if(!(cin>>i)||i<=last||i>=x.n)return 1;last=i;}x.f.push_back(move(f));}
 auto b=build(x);auto tree=group(x,false),hash=group(x,true);vector<V> ref(off(x.n)),o(ref.size());
 bits(x,b,ref,false);bits(x,b,o,true);if(o!=ref)return 2;delta(x,nullptr,o);if(o!=ref)return 3;delta(x,&tree,o);if(o!=ref)return 4;delta(x,&hash,o);if(o!=ref)return 5;
 int r=max(1,min(1000,int(2000000/max<size_t>(1,ref.size()))));
 vector<vector<double>> times(5);
 // Rotate execution order each round, compare all methods on identical prepared event input.
 for(int round=0;round<15;round++){for(int q=0;q<5;q++){int mode=(round+q)%5;auto t=chrono::steady_clock::now();for(int rep=0;rep<r;rep++){if(mode<2){auto p=build(x);bits(x,p,o,mode==1);}else if(mode==2){delta(x,nullptr,o);}else{auto g=group(x,mode==4);delta(x,&g,o);}asm volatile(""::"g"(o.data()):"memory");}times[mode].push_back(chrono::duration<double,micro>(chrono::steady_clock::now()-t).count()/r);}}
 for(auto&t:times)sort(t.begin(),t.end());
 cout<<"{\"n\":"<<x.n<<",\"d\":"<<d<<",\"groups\":"<<tree.size()<<",\"pairs\":"<<o.size()<<",\"reps\":"<<r<<",\"scalar_total_us\":"<<times[0][7]<<",\"avx512_total_us\":"<<times[1][7]<<",\"raw_delta_total_us\":"<<times[2][7]<<",\"tree_delta_total_us\":"<<times[3][7]<<",\"hash_delta_total_us\":"<<times[4][7]<<",\"equal\":true}"<<endl;
}