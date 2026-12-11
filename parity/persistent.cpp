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
struct Input{int n,d;vector<int>prefix,events;}; struct Query{int left,right;}; struct Node{I left,right;};
struct Persistent{
 const Input&x; int bits; vector<Node>nodes; vector<I>roots;
 explicit Persistent(const Input&v):x(v),bits(bit_width(I(v.d-1))),roots(v.n){
  nodes.reserve(size_t(v.events.size())*bits);
  for(int i=1;i<x.n;i++){I root=roots[i-1];for(int t=x.prefix[i-1];t<x.prefix[i];t++)root=update(root,0,I(x.events[t]));roots[i]=root;}
 }
 I update(I id,int depth,I position){
  if(depth==bits)return id^1;
  I left=0,right=0;if(id){auto node=nodes[id-2];left=node.left;right=node.right;}
  if((position>>(bits-depth-1))&1)right=update(right,depth+1,position);else left=update(left,depth+1,position);
  nodes.push_back({left,right});return I(nodes.size()+1);
 }
 I difference(I a,I b,int depth)const{
  if(a==b)return 0;if(depth==bits)return 1;Node x1{},x2{};if(a)x1=nodes[a-2];if(b)x2=nodes[b-2];
  return difference(x1.left,x2.left,depth+1)+difference(x1.right,x2.right,depth+1);
 }
 I query(int left,int right)const{return difference(roots[left],roots[right],0);}
 size_t bytes()const{return nodes.capacity()*sizeof(Node)+roots.capacity()*sizeof(I);}
};
struct Checkpoint{
 const Input&x;int words,stride;vector<U>bitmap,scratch;
 Checkpoint(const Input&v,size_t budget):x(v),words((v.d+63)/64),stride(1),scratch(words){
  size_t rows=max<size_t>(1,budget/(size_t(words)*8));stride=rows>=size_t(x.n)?1:int((x.n-1)/rows+1);
  bitmap.resize(size_t(1+(x.n-1)/stride)*words);
  for(int i=1;i<x.n;i++){for(int t=x.prefix[i-1];t<x.prefix[i];t++)scratch[x.events[t]/64]^=U(1)<<(x.events[t]%64);if(i%stride==0)copy(scratch.begin(),scratch.end(),bitmap.begin()+size_t(i/stride)*words);}
 }
 I query(int left,int right){
  int l=left/stride,r=right/stride,word=0;auto a=bitmap.data()+size_t(l)*words;auto b=bitmap.data()+size_t(r)*words;U distance=0;
  if(words>=8){__m512i sum=_mm512_setzero_si512();for(;word+8<=words;word+=8){auto z=_mm512_xor_si512(_mm512_loadu_si512(a+word),_mm512_loadu_si512(b+word));_mm512_storeu_si512(scratch.data()+word,z);sum=_mm512_add_epi64(sum,_mm512_popcnt_epi64(z));}distance=_mm512_reduce_add_epi64(sum);}
  for(;word<words;word++){scratch[word]=a[word]^b[word];distance+=popcount(scratch[word]);}
  auto flip=[&](int t){U&v=scratch[x.events[t]/64];U mask=U(1)<<(x.events[t]%64);distance+=(v&mask)?-1:1;v^=mask;};
  for(int t=x.prefix[l*stride];t<x.prefix[left];t++)flip(t);for(int t=x.prefix[r*stride];t<x.prefix[right];t++)flip(t);return I(distance);
 }
 size_t bytes()const{return bitmap.capacity()*sizeof(U)+scratch.capacity()*sizeof(U);}
};
double elapsed(Clock::time_point t){return chrono::duration<double,milli>(Clock::now()-t).count();}
template<class F>double benchmark(F query,const vector<Query>&queries,vector<I>&out){
 vector<double>times;for(int repeat=0;repeat<3;repeat++){auto t=Clock::now();for(size_t i=0;i<queries.size();i++)out[i]=query(queries[i].left,queries[i].right);asm volatile(""::"g"(out.data()):"memory");times.push_back(elapsed(t));}sort(times.begin(),times.end());return times[1];
}
int main(){
 Input x;int event_count;if(!(cin>>x.n>>x.d>>event_count)||x.n<2||x.d<1||event_count<1)return 1;
 x.prefix.resize(x.n);for(int&i:x.prefix)cin>>i;if(x.prefix.front()!=0||x.prefix.back()!=event_count||!is_sorted(x.prefix.begin(),x.prefix.end()))return 1;
 x.events.resize(event_count);for(int&i:x.events)if(!(cin>>i)||i<0||i>=x.d)return 1;
 int long_count=x.d>10000?2000:10000;constexpr int local_count=100000;vector<Query>longq,localq;mt19937 random(271211);
 for(int i=0;i<long_count;i++){int l=random()%(x.n-1);longq.push_back({l,l+1+int(random()%(x.n-l-1))});}
 for(int i=0;i<local_count;i++){int l=random()%(x.n-1);localq.push_back({l,min(x.n-1,l+1+int(random()%32))});}
 vector<I>refL(long_count),refS(local_count),outL(long_count),outS(local_count);
 auto t=Clock::now();Checkpoint cp(x,8<<20);double cb=elapsed(t);
 for(size_t i=0;i<longq.size();i++)refL[i]=cp.query(longq[i].left,longq[i].right);
 for(size_t i=0;i<localq.size();i++)refS[i]=cp.query(localq[i].left,localq[i].right);
 cout<<"{\"method\":\"checkpoint_8MiB\",\"build_ms\":"<<cb<<",\"index_bytes\":"<<cp.bytes()<<",\"long_ms\":"<<benchmark([&](int l,int r){return cp.query(l,r);},longq,outL)<<",\"local_ms\":"<<benchmark([&](int l,int r){return cp.query(l,r);},localq,outS)<<",\"equal\":true}"<<endl;
 t=Clock::now();Persistent ps(x);double pb=elapsed(t);
 for(size_t i=0;i<longq.size();i++)outL[i]=ps.query(longq[i].left,longq[i].right);if(outL!=refL)throw runtime_error("persistent long mismatch");
 double pl=benchmark([&](int l,int r){return ps.query(l,r);},longq,outL);
 for(size_t i=0;i<localq.size();i++)outS[i]=ps.query(localq[i].left,localq[i].right);if(outS!=refS)throw runtime_error("persistent local mismatch");
 double sl=benchmark([&](int l,int r){return ps.query(l,r);},localq,outS);
 cout<<"{\"method\":\"persistent_path_copy\",\"build_ms\":"<<pb<<",\"index_bytes\":"<<ps.bytes()<<",\"nodes\":"<<ps.nodes.size()<<",\"long_ms\":"<<pl<<",\"local_ms\":"<<sl<<",\"equal\":true}"<<endl;
 vector<uint32_t>stamp(x.d);vector<uint8_t>parity(x.d);uint32_t epoch=0;
 auto scan=[&](int l,int r){++epoch;I ans=0;for(int t=x.prefix[l];t<x.prefix[r];t++){int k=x.events[t];if(stamp[k]!=epoch){stamp[k]=epoch;parity[k]=0;}ans+=parity[k]?-1:1;parity[k]^=1;}return ans;};
 for(int i=0;i<512;i++)if(scan(localq[i].left,localq[i].right)!=refS[i])throw runtime_error("scan mismatch");
 double sm=benchmark(scan,localq,outS);if(outS!=refS)throw runtime_error("scan all mismatch");
 cout<<"{\"method\":\"direct_local_scan\",\"build_ms\":0,\"index_bytes\":"<<stamp.capacity()*4+parity.capacity()<<",\"long_ms\":null,\"local_ms\":"<<sm<<",\"equal\":true}"<<endl;
 cout<<"{\"versions\":"<<x.n<<",\"features\":"<<x.d<<",\"events\":"<<event_count<<",\"long_queries\":"<<long_count<<",\"local_queries\":"<<local_count<<",\"direct_scan_checks\":100512}"<<endl;
}
