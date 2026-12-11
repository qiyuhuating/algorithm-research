#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <malloc.h>
#include <new>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <immintrin.h>
using namespace std;
using U=uint64_t;using I=uint32_t;using Clock=chrono::steady_clock;
static bool track=false;static size_t live=0,peak=0;
extern "C" void* tmalloc(size_t n){void*p=malloc(n?n:1);if(!p)abort();if(track){live+=malloc_usable_size(p);peak=max(peak,live);}return p;}
extern "C" void tfree(void*p){if(p){if(track)live-=malloc_usable_size(p);free(p);}}
extern "C" void* trealloc(void*p,size_t n){if(!n){tfree(p);return nullptr;}if(!p)return tmalloc(n);size_t old=malloc_usable_size(p);void*q=realloc(p,n);if(!q)abort();if(track){live=live-old+malloc_usable_size(q);peak=max(peak,live);}return q;}
extern "C" void* tcalloc(size_t n,size_t s){void*p=calloc(n,s);if(!p)abort();if(track){live+=malloc_usable_size(p);peak=max(peak,live);}return p;}
extern "C" void* taligned(size_t a,size_t n){void*p=nullptr;if(posix_memalign(&p,a,n?n:1))abort();if(track){live+=malloc_usable_size(p);peak=max(peak,live);}return p;}
void* operator new(size_t n){return tmalloc(n);}void operator delete(void*p)noexcept{tfree(p);}void operator delete(void*p,size_t)noexcept{tfree(p);}
void* operator new[](size_t n){return tmalloc(n);}void operator delete[](void*p)noexcept{tfree(p);}void operator delete[](void*p,size_t)noexcept{tfree(p);}
extern "C" {void rb_init();void* rb_new();void* rb_copy(void*);void rb_flip(void*,I);I rb_dist(void*,void*);void rb_free(void*);}
struct Input{int n,d;vector<int>p,a;};
struct Q{int l,r;};
struct Level{vector<U>b;vector<I>rank;I zeros=0;I ones(I i)const{I w=i/64,k=i%64;return rank[w]+(k?popcount(b[w]&((U(1)<<k)-1)):0);}};
struct Wavelet{
 vector<Level>ls;
 Wavelet()=default;
 Wavelet(vector<I>v,int bits){
  if(v.empty())return;vector<I>tmp(v.size());ls.reserve(bits);
  for(int s=bits-1;s>=0;s--){Level a;a.b.assign((v.size()+63)/64,0);I z=0;for(I i=0;i<v.size();i++){if(v[i]>>s&1)a.b[i/64]|=U(1)<<(i%64);else z++;}
   a.zeros=z;a.rank.resize(a.b.size()+1);for(I i=0;i<a.b.size();i++)a.rank[i+1]=a.rank[i]+popcount(a.b[i]);
   I l=0,r=z;for(I x:v)tmp[(x>>s&1)?r++:l++]=x;v.swap(tmp);ls.push_back(move(a));}
 }
 I ge(I end,I key)const{if(!end)return 0;I l=0,r=end,less=0;int s=int(ls.size())-1;
  for(auto&v:ls){I a=v.ones(l),b=v.ones(r);if(key>>s&1){less+=(r-l)-(b-a);l=v.zeros+a;r=v.zeros+b;}else{l-=a;r-=b;}s--;}return end-less;
 }
};
struct Checkpoint{
 const Input&x;vector<int>id;int w=0,stride=1;vector<U>b,cur;
 Checkpoint(const Input&in,vector<int>map,int k,size_t budget):x(in),id(move(map)),w((k+63)/64){
  if(!w)return;size_t rows=max<size_t>(1,budget/(size_t(w)*8));stride=rows>=size_t(x.n)?1:int((x.n-1)/rows+1);b.resize(size_t(1+(x.n-1)/stride)*w);cur.resize(w);
  for(int i=1;i<x.n;i++){for(int t=x.p[i-1];t<x.p[i];t++){int k=id[x.a[t]];if(k>=0)cur[k/64]^=U(1)<<(k%64);}if(i%stride==0)copy(cur.begin(),cur.end(),b.begin()+size_t(i/stride)*w);}
 }
 I query(int l,int r){if(!w)return 0;int L=l/stride,R=r/stride,j=0;auto a=b.data()+size_t(L)*w,c=b.data()+size_t(R)*w;U dist=0;
  if(w>=8){__m512i s=_mm512_setzero_si512();for(;j+8<=w;j+=8){auto z=_mm512_xor_si512(_mm512_loadu_si512(a+j),_mm512_loadu_si512(c+j));_mm512_storeu_si512(cur.data()+j,z);s=_mm512_add_epi64(s,_mm512_popcnt_epi64(z));}dist=_mm512_reduce_add_epi64(s);}
  for(;j<w;j++){cur[j]=a[j]^c[j];dist+=popcount(cur[j]);}
  auto flip=[&](int t){int k=id[x.a[t]];if(k<0)return;U&v=cur[k/64];U m=U(1)<<(k%64);dist+=(v&m)?-1:1;v^=m;};
  for(int t=x.p[L*stride];t<x.p[l];t++)flip(t);for(int t=x.p[R*stride];t<x.p[r];t++)flip(t);return I(dist);
 }
};
vector<int>identity_map(int d){vector<int>id(d);for(int i=0;i<d;i++)id[i]=i;return id;}
struct Online{
 const Input&x;vector<I>light,pos,neg;Wavelet plus,minus;Checkpoint*heavy=nullptr;
 Online(const Input&in,int T,size_t budget):x(in),light(x.n),pos(x.n),neg(x.n){
  vector<int>f(x.d),id(x.d,-1);for(int k:x.a)f[k]++;int h=0;for(int k=0;k<x.d;k++)if(f[k]>T)id[k]=h++;
  vector<vector<I>>seen(x.d);vector<I>p,m;
  for(int i=1;i<x.n;i++){light[i]=light[i-1];for(int t=x.p[i-1];t<x.p[i];t++){int k=x.a[t];if(id[k]>=0)continue;light[i]++;auto&v=seen[k];bool positive=true;for(auto j=v.rbegin();j!=v.rend();++j){(positive?p:m).push_back(*j);positive=!positive;}if(f[k]>1)v.push_back(t+1);}
   pos[i]=p.size();neg[i]=m.size();}
  int bits=bit_width(I(x.a.size()));plus=Wavelet(move(p),bits);minus=Wavelet(move(m),bits);heavy=new Checkpoint(x,move(id),h,budget);
 }
 ~Online(){delete heavy;}
 I query(int l,int r){I key=x.p[l]+1;int64_t pairs=int64_t(plus.ge(pos[r],key))-minus.ge(neg[r],key);return I(int64_t(light[r]-light[l])-2*pairs+heavy->query(l,r));}
};
struct Roaring{
 vector<void*>b;
 Roaring(const Input&x){b.reserve(x.n);b.push_back(rb_new());for(int i=1;i<x.n;i++){void*p=rb_copy(b.back());for(int t=x.p[i-1];t<x.p[i];t++)rb_flip(p,x.a[t]);b.push_back(p);}}
 ~Roaring(){for(void*p:b)rb_free(p);}
 I query(int l,int r){return rb_dist(b[l],b[r]);}
};
double ms(Clock::time_point t){return chrono::duration<double,milli>(Clock::now()-t).count();}
struct Result{size_t resident,peak;};
template<class Make>Result test(const char*name,Make make,const vector<vector<Q>>&qs,vector<vector<I>>&ref,vector<I>&out,bool oracle){
 live=peak=0;track=true;auto t=Clock::now();auto idx=make();double build=ms(t);size_t resident=live,build_peak=peak;track=false;
 vector<double>times;
 for(size_t b=0;b<qs.size();b++){auto&q=qs[b];vector<double>v;for(int r=0;r<5;r++){auto t=Clock::now();for(size_t i=0;i<q.size();i++)out[i]=idx->query(q[i].l,q[i].r);asm volatile(""::"g"(out.data()):"memory");v.push_back(ms(t));}
  if(oracle)copy(out.begin(),out.begin()+q.size(),ref[b].begin());else if(!equal(out.begin(),out.begin()+q.size(),ref[b].begin()))throw runtime_error("query mismatch");
  sort(v.begin(),v.end());times.push_back(v[2]);}
 track=true;delete idx;track=false;if(live)throw runtime_error("tracked allocation imbalance");
 cout<<"{\"method\":\""<<name<<"\",\"build_ms\":"<<build<<",\"resident_bytes\":"<<resident<<",\"build_peak_bytes\":"<<build_peak<<",\"long_ms\":"<<times[0]<<",\"local_ms\":"<<times[1]<<",\"equal\":true}"<<endl;return{resident,build_peak};
}
int main(){rb_init();Input x;int E;if(!(cin>>x.n>>x.d>>E)||x.n<2||x.d<1||E<1)return 1;x.p.resize(x.n);for(int&i:x.p)cin>>i;if(x.p.front()!=0||x.p.back()!=E||!is_sorted(x.p.begin(),x.p.end()))return 1;x.a.resize(E);for(int&i:x.a)if(!(cin>>i)||i<0||i>=x.d)return 1;
 int count=100000;vector<vector<Q>>qs(2);for(int local=0;local<2;local++){mt19937 g(261211+local);for(int i=0;i<count;i++){int l=g()%(x.n-1),r=local?min(x.n-1,l+1+int(g()%32)):l+1+g()%(x.n-l-1);qs[local].push_back({l,r});}}
 vector<vector<I>>ref(2,vector<I>(count));vector<I>out(count);
 size_t cap=8<<20;test("checkpoint_8MiB",[&]{return new Checkpoint(x,identity_map(x.d),x.d,cap);},qs,ref,out,true);
 for(int b=0;b<2;b++){vector<uint8_t>v(x.d);for(int i=0;i<256;i++){fill(v.begin(),v.end(),0);auto q=qs[b][i];I ans=0;for(int t=x.p[q.l];t<x.p[q.r];t++){auto&k=v[x.a[t]];ans+=k?-1:1;k^=1;}if(ans!=ref[b][i])return 3;}}
 test("roaring_full",[&]{return new Roaring(x);},qs,ref,out,false);
 for(int T:{2,4,8}){string name="online_T"+to_string(T);auto m=test(name.c_str(),[&]{return new Online(x,T,cap);},qs,ref,out,false);string ck="checkpoint_match_T"+to_string(T);size_t fixed=size_t(x.d)*sizeof(int)+size_t((x.d+63)/64)*8+sizeof(Checkpoint);test(ck.c_str(),[&]{return new Checkpoint(x,identity_map(x.d),x.d,m.resident>fixed?m.resident-fixed:1);},qs,ref,out,false);}
 cout<<"{\"versions\":"<<x.n<<",\"features\":"<<x.d<<",\"events\":"<<E<<",\"queries_per_class\":"<<count<<",\"scan_oracle_checks\":512}"<<endl;
}
