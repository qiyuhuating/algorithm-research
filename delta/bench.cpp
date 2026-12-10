#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using U=uint64_t; using I=int64_t;
struct G { vector<int> f; int w; };
struct B { int w,words; vector<U> v; };
int main(){
 int n,d; if(!(cin>>n>>d)||n<2||d<0)return 1;
 vector<G> raw; map<vector<int>,int> grouped;
 for(int k=0;k<d;k++){int c;if(!(cin>>c)||c<1||c>=n)return 1;vector<int> v(c);int last=0;for(auto &i:v){if(!(cin>>i)||i<=last||i>=n)return 1;last=i;}raw.push_back({v,1});grouped[v]++;}
 vector<G> groups; for(auto &[v,w]:grouped)groups.push_back({v,w});
 auto build=[&](const vector<G>& gs){
  map<int,vector<const G*>> buckets;for(auto &g:gs)buckets[g.w].push_back(&g);
  vector<B> bs;
  for(auto &[w,rows]:buckets){int words=(rows.size()+63)/64;B b{w,words,vector<U>(size_t(n)*words)};
   for(int k=0;k<(int)rows.size();k++){auto &v=rows[k]->f;size_t p=0;bool on=false;for(int i=0;i<n;i++){if(p<v.size()&&v[p]==i){on=!on;p++;}if(on)b.v[size_t(i)*words+k/64]|=U(1)<<(k%64);}}
   bs.push_back(move(b));
  }return bs;
 };
 auto dense=build(raw), weighted=build(groups);
 auto bit=[&](const vector<B>& bs, vector<I>& out){for(int i=1;i<n;i++)for(int j=0;j<i;j++){I a=0;for(auto &b:bs){I s=0;for(int k=0;k<b.words;k++)s+=popcount(b.v[size_t(i)*b.words+k]^b.v[size_t(j)*b.words+k]);a+=s*b.w;}out[size_t(i)*n+j]=a;}};
 auto delta=[&](const vector<G>& gs,vector<I>& out){
  fill(out.begin(),out.end(),0);
  for(auto &g:gs){auto &f=g.f;for(int a=0;a<(int)f.size();a++){I s=(a%2?-g.w:g.w);out[size_t(f[a])*n]+=s;for(int b=0;b<a;b++)out[size_t(f[a])*n+f[b]]+=(a%2==b%2?-2LL*g.w:2LL*g.w);}}
  for(int i=1;i<n;i++){out[size_t(i)*n]+=out[size_t(i-1)*n];for(int j=1;j<i;j++)out[size_t(i)*n+j]+=out[size_t(i-1)*n+j]+out[size_t(i)*n+j-1]-out[size_t(i-1)*n+j-1];}
 };
 vector<I> ref(size_t(n)*n),out(size_t(n)*n);bit(dense,ref);delta(raw,out);if(out!=ref)return 2;delta(groups,out);if(out!=ref)return 3;fill(out.begin(),out.end(),0);bit(weighted,out);if(out!=ref)return 4;
 auto bench=[&](auto fn){vector<double> ts;for(int b=0;b<15;b++){auto t=chrono::steady_clock::now();for(int r=0;r<1000;r++){fn(out);asm volatile("" : : "g"(out.data()) : "memory");}auto e=chrono::steady_clock::now();ts.push_back(chrono::duration<double,micro>(e-t).count()/1000);}sort(ts.begin(),ts.end());return ts[7];};
 int words=0;for(auto &b:weighted)words+=b.words;
 cout<<"{\"versions\":"<<n<<",\"features\":"<<d<<",\"flip_signatures\":"<<groups.size()<<",\"weighted_words\":"<<words<<",\"plain_bitset_us\":"<<bench([&](auto &o){bit(dense,o);})<<",\"weighted_bitset_us\":"<<bench([&](auto &o){bit(weighted,o);})<<",\"delta_us\":"<<bench([&](auto &o){delta(raw,o);})<<",\"grouped_delta_us\":"<<bench([&](auto &o){delta(groups,o);})<<",\"all_pairs_equal\":true}"<<endl;
}
