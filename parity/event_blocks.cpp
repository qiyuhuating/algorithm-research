#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
#include <immintrin.h>
using namespace std;
using U=uint64_t; using I=uint32_t; using Clock=chrono::steady_clock;
struct Input{int n,d;vector<int>prefix,events;};
struct Query{int left,right;};
double elapsed(Clock::time_point t){return chrono::duration<double,milli>(Clock::now()-t).count();}
struct VersionCheckpoint{
 const Input&x;int words,stride;vector<U>bitmap,scratch;
 VersionCheckpoint(const Input&v,size_t budget):x(v),words((v.d+63)/64),stride(1),scratch(words){
  size_t rows=max<size_t>(1,budget/(size_t(words)*8));
  stride=rows>=size_t(x.n)?1:int((x.n-1)/rows+1);
  bitmap.resize(size_t(1+(x.n-1)/stride)*words);
  for(int i=1;i<x.n;i++){
   for(int t=x.prefix[i-1];t<x.prefix[i];t++)scratch[x.events[t]/64]^=U(1)<<(x.events[t]%64);
   if(i%stride==0)copy(scratch.begin(),scratch.end(),bitmap.begin()+size_t(i/stride)*words);
  }
 }
 I query(int left,int right){
  int l=left/stride,r=right/stride,j=0;
  const U*a=bitmap.data()+size_t(l)*words;const U*b=bitmap.data()+size_t(r)*words;U d=0;
  if(words>=8){__m512i sum=_mm512_setzero_si512();for(;j+8<=words;j+=8){auto z=_mm512_xor_si512(_mm512_loadu_si512(a+j),_mm512_loadu_si512(b+j));_mm512_storeu_si512(scratch.data()+j,z);sum=_mm512_add_epi64(sum,_mm512_popcnt_epi64(z));}d=_mm512_reduce_add_epi64(sum);}
  for(;j<words;j++){scratch[j]=a[j]^b[j];d+=popcount(scratch[j]);}
  auto flip=[&](int t){U&v=scratch[x.events[t]/64];U m=U(1)<<(x.events[t]%64);d+=(v&m)?-1:1;v^=m;};
  for(int t=x.prefix[l*stride];t<x.prefix[left];t++)flip(t);
  for(int t=x.prefix[r*stride];t<x.prefix[right];t++)flip(t);
  return I(d);
 }
 size_t bytes()const{return bitmap.capacity()*8+scratch.capacity()*8;}
};
struct EventBlockHybrid{
 const Input&x;int words,block,scan_threshold;vector<U>bitmap,scratch;vector<uint32_t>stamp;vector<uint8_t>parity;uint32_t epoch=0;
 EventBlockHybrid(const Input&v,int factor):x(v),words((v.d+63)/64),block(max(1,(words+factor-1)/factor)),scan_threshold(words+2*block),scratch(words),stamp(v.d),parity(v.d){
  int rows=v.events.size()/block+1;bitmap.resize(size_t(rows)*words);
  for(int t=0;t<(int)v.events.size();t++){int k=v.events[t];scratch[k/64]^=U(1)<<(k%64);if((t+1)%block==0)copy(scratch.begin(),scratch.end(),bitmap.begin()+size_t((t+1)/block)*words);}
 }
 I scan(int left,int right){
  ++epoch;I answer=0;
  for(int t=left;t<right;t++){int k=x.events[t];if(stamp[k]!=epoch){stamp[k]=epoch;parity[k]=0;}answer+=parity[k]?-1:1;parity[k]^=1;}
  return answer;
 }
 I query(int left,int right){
  int L=x.prefix[left],R=x.prefix[right];
  if(R-L<=scan_threshold)return scan(L,R);
  int a=L/block,z=R/block,j=0;
  const U*p=bitmap.data()+size_t(a)*words;const U*q=bitmap.data()+size_t(z)*words;U d=0;
  if(words>=8){__m512i sum=_mm512_setzero_si512();for(;j+8<=words;j+=8){auto v=_mm512_xor_si512(_mm512_loadu_si512(p+j),_mm512_loadu_si512(q+j));_mm512_storeu_si512(scratch.data()+j,v);sum=_mm512_add_epi64(sum,_mm512_popcnt_epi64(v));}d=_mm512_reduce_add_epi64(sum);}
  for(;j<words;j++){scratch[j]=p[j]^q[j];d+=popcount(scratch[j]);}
  auto flip=[&](int t){U&v=scratch[x.events[t]/64];U m=U(1)<<(x.events[t]%64);d+=(v&m)?-1:1;v^=m;};
  for(int t=a*block;t<L;t++)flip(t);
  for(int t=z*block;t<R;t++)flip(t);
  return I(d);
 }
 size_t bytes()const{return bitmap.capacity()*8+scratch.capacity()*8+stamp.capacity()*4+parity.capacity();}
};
template<class F>double benchmark(F query,const vector<Query>&queries,vector<I>&out){
 vector<double>times;
 for(int repeat=0;repeat<3;repeat++){auto t=Clock::now();for(size_t i=0;i<queries.size();i++)out[i]=query(queries[i].left,queries[i].right);asm volatile(""::"g"(out.data()):"memory");times.push_back(elapsed(t));}
 sort(times.begin(),times.end());return times[1];
}
int main(){
 Input x;int E;if(!(cin>>x.n>>x.d>>E)||x.n<2||x.d<1||E<1)return 1;
 x.prefix.resize(x.n);for(int&i:x.prefix)cin>>i;
 if(x.prefix.front()!=0||x.prefix.back()!=E||!is_sorted(x.prefix.begin(),x.prefix.end()))return 1;
 x.events.resize(E);for(int&i:x.events)if(!(cin>>i)||i<0||i>=x.d)return 1;
 int long_count=x.d>10000?2000:10000;constexpr int local_count=100000;
 vector<Query>longq,localq;mt19937 random(271211);
 for(int i=0;i<long_count;i++){int l=random()%(x.n-1);longq.push_back({l,l+1+int(random()%(x.n-l-1))});}
 for(int i=0;i<local_count;i++){int l=random()%(x.n-1);localq.push_back({l,min(x.n-1,l+1+int(random()%32))});}
 vector<I>refL(long_count),refS(local_count),outL(long_count),outS(local_count);
 VersionCheckpoint reference(x,8<<20);
 for(int i=0;i<long_count;i++)refL[i]=reference.query(longq[i].left,longq[i].right);
 for(int i=0;i<local_count;i++)refS[i]=reference.query(localq[i].left,localq[i].right);
 cout<<"{\"method\":\"version_checkpoint\",\"bytes\":"<<reference.bytes()
     <<",\"long_ms\":"<<benchmark([&](int l,int r){return reference.query(l,r);},longq,outL)
     <<",\"local_ms\":"<<benchmark([&](int l,int r){return reference.query(l,r);},localq,outS)<<"}"<<endl;
 for(int factor:{1,2,4,8}){
  auto t=Clock::now();EventBlockHybrid index(x,factor);double build=elapsed(t);
  for(int i=0;i<long_count;i++)outL[i]=index.query(longq[i].left,longq[i].right);
  if(outL!=refL)throw runtime_error("long query mismatch");
  double long_ms=benchmark([&](int l,int r){return index.query(l,r);},longq,outL);
  for(int i=0;i<local_count;i++)outS[i]=index.query(localq[i].left,localq[i].right);
  if(outS!=refS)throw runtime_error("local query mismatch");
  double local_ms=benchmark([&](int l,int r){return index.query(l,r);},localq,outS);
  cout<<"{\"factor\":"<<factor<<",\"block\":"<<index.block
      <<",\"scan_threshold\":"<<index.scan_threshold<<",\"build_ms\":"<<build
      <<",\"bytes\":"<<index.bytes()<<",\"long_ms\":"<<long_ms
      <<",\"local_ms\":"<<local_ms<<",\"equal\":true}"<<endl;
 }
}
