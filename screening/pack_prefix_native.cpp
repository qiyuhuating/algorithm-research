#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
#include <sys/resource.h>
using namespace std;
using U=uint64_t;using I=uint32_t;using H=array<U,256>;
constexpr I NONE=numeric_limits<I>::max();
struct Op{U a,b,s;bool copy;};
struct Node{I base;U size;vector<uint8_t> data;vector<Op> ops;};
template<class T>T read(){T x;if(!cin.read(reinterpret_cast<char*>(&x),sizeof x))throw runtime_error("truncated input");return x;}
vector<Node> load(){
 I n=read<I>();vector<Node>v;v.reserve(n);
 for(I i=0;i<n;i++){Node x;x.base=read<I>();x.size=read<U>();U len=read<U>();I m=read<I>();if(x.base!=NONE&&x.base>=i)throw runtime_error("base order");x.data.resize(len);if(len&&!cin.read(reinterpret_cast<char*>(x.data.data()),len))throw runtime_error("data");
 U a=0;for(I j=0;j<m;j++){U l=read<U>(),s=read<U>();bool cp=read<uint8_t>();if(!l||l>x.size-a||(cp&&x.base==NONE))throw runtime_error("op");U limit=cp?v[x.base].size:x.data.size();if(s>limit||l>limit-s)throw runtime_error("range");x.ops.push_back({a,a+l,s,cp});a+=l;}
 if(x.base==NONE?(m||len!=x.size):(a!=x.size))throw runtime_error("size");v.push_back(move(x));}
 return v;
}
H hist(const uint8_t*p,U n){array<H,4>h{};U i=0;for(;i+4<=n;i+=4){++h[0][p[i]];++h[1][p[i+1]];++h[2][p[i+2]];++h[3][p[i+3]];}for(;i<n;i++)++h[0][p[i]];for(int k=0;k<256;k++)h[0][k]+=h[1][k]+h[2][k]+h[3][k];return h[0];}
vector<I> refs(const vector<Node>&v){vector<I>r(v.size());for(auto&n:v)if(n.base!=NONE)++r[n.base];return r;}
struct Stats{U scan=0,points=0,peak=0;};
void direct(const vector<Node>&v,vector<H>&out,Stats&st){
 auto r=refs(v);vector<vector<uint8_t>> cache(v.size());U live=0;
 for(I k=0;k<v.size();k++){auto&n=v[k];if(n.base==NONE){out[k]=hist(n.data.data(),n.size);}
 else {auto&b=v[n.base].base==NONE?v[n.base].data:cache[n.base];vector<uint8_t>buf(n.size);for(auto&o:n.ops){const auto&s=o.copy?b:n.data;copy_n(s.data()+o.s,o.b-o.a,buf.data()+o.a);}
 live+=buf.size();st.peak=max(st.peak,live);out[k]=hist(buf.data(),buf.size());
 if(!--r[n.base]&&v[n.base].base!=NONE){live-=cache[n.base].size();vector<uint8_t>().swap(cache[n.base]);}
 if(r[k])cache[k]=move(buf);else live-=buf.size();}
 st.scan+=n.size;}
}
void add_slice(H&h,const vector<uint8_t>&d,U s,U n){for(U i=0;i<n;i++)++h[d[s+i]];}
void plusdiff(H&dst,const H&cur,const H&a,const H&b){for(I c=0;c<256;c++)dst[c]=cur[c]+b[c]-a[c];}
void prefix(const vector<Node>&v,vector<H>&out,Stats&st){
 vector<vector<U>> need(v.size());
 for(I k=0;k<v.size();k++){auto&n=v[k];need[k].push_back(0);need[k].push_back(n.size);for(auto&o:n.ops)if(o.copy){need[n.base].push_back(o.s);need[n.base].push_back(o.s+o.b-o.a);}}
 for(size_t k=v.size();k-->0;){auto&n=v[k];auto&q=need[k];sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());st.points+=q.size();if(n.base==NONE)continue;size_t j=0;
 for(U t:q){if(!t||t==n.size)continue;while(n.ops[j].b<t)++j;auto&o=n.ops[j];if(o.copy&&o.a<t&&t<o.b)need[n.base].push_back(o.s+t-o.a);}}
 auto r=refs(v);vector<vector<H>> cache(v.size());U live=0;
 auto rank=[&](I k,U pos)->const H&{auto&q=need[k];auto it=lower_bound(q.begin(),q.end(),pos);if(it==q.end()||*it!=pos)throw runtime_error("missing rank");return cache[k][it-q.begin()];};
 for(I k=0;k<v.size();k++){auto&n=v[k];auto&q=need[k];vector<H>h(q.size());live+=h.size()*sizeof(H);st.peak=max(st.peak,live);H cur{};size_t j=1;
 if(n.base==NONE){U prev=0;for(;j<q.size();j++){U t=q[j];add_slice(cur,n.data,prev,t-prev);st.scan+=t-prev;h[j]=cur;prev=t;}}
 else {for(auto&o:n.ops){if(o.copy){const H&a=rank(n.base,o.s);while(j<q.size()&&q[j]<=o.b){plusdiff(h[j],cur,a,rank(n.base,o.s+q[j]-o.a));++j;}plusdiff(cur,cur,a,rank(n.base,o.s+o.b-o.a));}
 else {U prev=o.a;while(j<q.size()&&q[j]<=o.b){U t=q[j];add_slice(cur,n.data,o.s+prev-o.a,t-prev);st.scan+=t-prev;h[j]=cur;++j;prev=t;}add_slice(cur,n.data,o.s+prev-o.a,o.b-prev);st.scan+=o.b-prev;}}
 if(!--r[n.base]){live-=cache[n.base].size()*sizeof(H);vector<H>().swap(cache[n.base]);vector<U>().swap(need[n.base]);}}
 if(j!=q.size())throw runtime_error("rank sweep");out[k]=h.back();if(r[k])cache[k]=move(h);else{live-=h.size()*sizeof(H);vector<U>().swap(q);}}
}
double ms(chrono::steady_clock::time_point t){return chrono::duration<double,milli>(chrono::steady_clock::now()-t).count();}
long rss(){rusage r{};getrusage(RUSAGE_SELF,&r);return r.ru_maxrss;}
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);auto v=load();vector<H>a(v.size());Stats sa,sb;
 if(argc==2){bool p=string(argv[1])=="prefix";auto t=chrono::steady_clock::now();if(p)prefix(v,a,sa);else direct(v,a,sa);double elapsed=ms(t);U sum=0;for(auto&h:a)for(U c:h)sum+=c;cout<<"{\"rss_kib\":"<<rss()<<",\"ms\":"<<elapsed<<",\"total\":"<<sum<<"}"<<endl;return 0;}
 vector<H>b(v.size());direct(v,a,sa);prefix(v,b,sb);if(a!=b)return 2;
 vector<double>times[2];for(int i=0;i<7;i++)for(int q=0;q<2;q++){int m=(i+q)%2;Stats s;auto t=chrono::steady_clock::now();if(m)prefix(v,b,s);else direct(v,b,s);times[m].push_back(ms(t));if(a!=b)return 3;}
 for(auto&t:times)sort(t.begin(),t.end());cout<<"{\"blobs\":"<<v.size()<<",\"direct_ms\":"<<times[0][3]<<",\"prefix_ms\":"<<times[1][3]<<",\"direct_scan\":"<<sa.scan<<",\"prefix_scan\":"<<sb.scan<<",\"endpoints\":"<<sb.points<<",\"peak_decoded_bytes\":"<<sa.peak<<",\"peak_rank_histogram_bytes\":"<<sb.peak<<",\"all_histograms_equal\":true}"<<endl;
}
