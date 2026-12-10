#include <immintrin.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>
using boost::multiprecision::cpp_int;
using Clock=std::chrono::steady_clock;
constexpr double INF=std::numeric_limits<double>::infinity();
struct I576 {
 std::array<uint64_t,9> v{};
 void word(unsigned j,uint64_t x,bool neg){
  while(x && j<v.size()){auto old=v[j];v[j]=neg?old-x:old+x;x=neg?(old<x):(v[j]<old);++j;}
 }
 void product(float a,float b){
  uint32_t u=std::bit_cast<uint32_t>(a),w=std::bit_cast<uint32_t>(b);
  unsigned e=(u>>23)&255,f=(w>>23)&255;
  uint64_t p=uint64_t((u&0x7fffff)|(e?0x800000:0))*((w&0x7fffff)|(f?0x800000:0));
  unsigned s=(e?e-1:0)+(f?f-1:0),j=s/64,k=s%64;bool neg=(u^w)>>31;
  word(j,p<<k,neg);if(k)word(j+1,p>>(64-k),neg);
 }
 friend bool operator<(const I576&a,const I576&b){bool sa=a.v[8]>>63,sb=b.v[8]>>63;if(sa!=sb)return sa;for(int j=8;j>=0;--j)if(a.v[j]!=b.v[j])return a.v[j]<b.v[j];return false;}
};
I576 exact(const float*q,const float*x,size_t d){I576 z;for(size_t j=0;j<d;++j)z.product(q[j],x[j]);return z;}
cpp_int decode(float x){uint32_t u=std::bit_cast<uint32_t>(x);unsigned e=(u>>23)&255;cpp_int z=(u&0x7fffff)|(e?0x800000:0);if(e)z<<=e-1;return u>>31?-z:z;}
cpp_int as_big(const I576& x){cpp_int z=0;for(int j=8;j>=0;--j){z<<=64;z+=x.v[j];}if(x.v[8]>>63)z-=cpp_int(1)<<576;return z;}
struct Interval{double lo,hi;};
// FP32 products are exact in FP64, with no underflow or overflow. No fast-math.
Interval dot(const float*q,const float*x,size_t d){
 __m256d s=_mm256_setzero_pd(),a=s;const __m256d sign=_mm256_set1_pd(-0.0);size_t j=0;
 for(;j+4<=d;j+=4){auto p=_mm256_mul_pd(_mm256_cvtps_pd(_mm_loadu_ps(q+j)),_mm256_cvtps_pd(_mm_loadu_ps(x+j)));s=_mm256_add_pd(s,p);a=_mm256_add_pd(a,_mm256_andnot_pd(sign,p));}
 alignas(32) double ss[4],aa[4];_mm256_store_pd(ss,s);_mm256_store_pd(aa,a);
 double sum=(ss[0]+ss[1])+(ss[2]+ss[3]),mag=(aa[0]+aa[1])+(aa[2]+aa[3]);
 for(;j<d;++j){double p=double(q[j])*x[j];sum+=p;mag+=std::abs(p);}
 // At most d+2 additions along any path; use 2(d+2)u to bound error relative to rounded abs sum.
 double err=std::nextafter(std::ldexp(double(d+2),-52)*mag,INF);
 return {std::nextafter(sum-err,-INF),std::nextafter(sum+err,INF)};
}
double norm_hi(const float*x,size_t d){return std::nextafter(std::sqrt(std::max(0.0,dot(x,x,d).hi)),INF);}
struct Item{uint32_t id;Interval s;};
struct Top {
 const float*q; const std::vector<float>&x;size_t d,k;std::vector<Item> v;size_t exact_calls=0;
 bool better(Item a,Item b){if(a.s.lo>b.s.hi)return true;if(a.s.hi<b.s.lo)return false;++exact_calls;auto aa=exact(q,&x[size_t(a.id)*d],d),bb=exact(q,&x[size_t(b.id)*d],d);return bb<aa || (!(aa<bb)&&a.id<b.id);}
 void add(uint32_t id){Item a{id,dot(q,&x[size_t(id)*d],d)};if(v.size()==k&&!better(a,v.back()))return;auto it=std::lower_bound(v.begin(),v.end(),a,[&](Item b,Item c){return better(b,c);});v.insert(it,a);if(v.size()>k)v.pop_back();}
 double theta()const{return v.size()==k?v.back().s.lo:-INF;}
 std::vector<uint32_t> ids()const{std::vector<uint32_t> z;for(auto a:v)z.push_back(a.id);return z;}
};
struct Result{std::vector<uint32_t> ids;size_t reads,exact_calls;double ms;};
struct Index{
 size_t n,d,r,k;const std::vector<float>&x;std::vector<float> p;std::vector<double> rho;std::vector<uint32_t> seed;std::vector<uint8_t> cached;std::vector<uint32_t> order;std::vector<float> lo,hi;std::vector<double> brho;static constexpr size_t B=256;
 Index(const std::vector<float>&x_,size_t n_,size_t d_,size_t r_,size_t k_):n(n_),d(d_),r(r_),k(k_),x(x_),p(n*r),rho(n),cached(n){
  std::vector<float> q(d);q[0]=1;Top t{q.data(),x,d,128};
  for(size_t i=0;i<n;++i){auto z=&x[i*d];std::copy_n(z,r,&p[i*r]);rho[i]=norm_hi(z+r,d-r);t.add(i);}
  seed=t.ids();for(auto i:seed)cached[i]=1;
  order.resize(n);for(uint32_t i=0;i<n;++i)order[i]=i;
  std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return x[size_t(a)*d]>x[size_t(b)*d];});
  std::vector<float> pp(n*r);std::vector<double> rr(n);
  size_t nb=(n+B-1)/B;lo.assign(nb*r,INFINITY);hi.assign(nb*r,-INFINITY);brho.assign(nb,0);
  for(size_t i=0;i<n;++i){auto id=order[i];auto b=i/B;std::copy_n(&p[size_t(id)*r],r,&pp[i*r]);rr[i]=rho[id];brho[b]=std::max(brho[b],rr[i]);for(size_t j=0;j<r;++j){lo[b*r+j]=std::min(lo[b*r+j],pp[i*r+j]);hi[b*r+j]=std::max(hi[b*r+j],pp[i*r+j]);}}
  p.swap(pp);rho.swap(rr);
 }
 Result search(const float*q,int filter)const{auto st=Clock::now();Top t{q,x,d,k};size_t reads=0;
  if(filter){for(auto i:seed){t.add(i);++reads;}double e=norm_hi(q+r,d-r);
   std::vector<float> corner(r);for(size_t b=0;b<brho.size();++b){
    if(filter==2){for(size_t j=0;j<r;++j)corner[j]=q[j]>=0?hi[b*r+j]:lo[b*r+j];double h=std::nextafter(dot(q,corner.data(),r).hi+std::nextafter(e*brho[b],INF),INF);if(h<t.theta())continue;}
    for(size_t i=b*B;i<std::min(n,(b+1)*B);++i){auto id=order[i];if(cached[id])continue;double h=std::nextafter(dot(q,&p[i*r],r).hi+std::nextafter(e*rho[i],INF),INF);if(h<t.theta())continue;t.add(id);++reads;}}

  }else{for(size_t i=0;i<n;++i){t.add(i);++reads;}}
  return {t.ids(),reads,t.exact_calls,std::chrono::duration<double,std::milli>(Clock::now()-st).count()};
 }
};
void check(){std::mt19937 g(311);size_t checks=0;for(int trial=0;trial<1500;++trial){size_t d=trial%5==0?768:32;std::vector<float>x(d),q(d);cpp_int expected=0;
 for(size_t i=0;i<d;++i){auto gen=[&](){uint32_t v=g();if(((v>>23)&255)==255)v^=1u<<23;return std::bit_cast<float>(v);};x[i]=gen();q[i]=gen();if(trial%3==0 && i%2==1){x[i]=-x[i-1];q[i]=q[i-1];}expected+=decode(x[i])*decode(q[i]);}
 auto z=exact(q.data(),x.data(),d);if(as_big(z)!=expected)throw std::runtime_error("exact mismatch");
 auto iv=dot(q.data(),x.data(),d);
 // Every finite FP64 bound is a dyadic rational. Compare by integer scaling without converting the oracle to float.
 auto scaled=[](double f){uint64_t v=std::bit_cast<uint64_t>(f);unsigned e=(v>>52)&2047;cpp_int a=(v&0xfffffffffffffull)|(e?0x10000000000000ull:0);if(e)a<<=e-1;if(v>>63)a=-a;return a;};
 cpp_int target=expected<<776;if(scaled(iv.lo)>target||scaled(iv.hi)<target)throw std::runtime_error("interval mismatch");
 size_t r=d/4;double h=std::nextafter(dot(q.data(),x.data(),r).hi+std::nextafter(norm_hi(q.data()+r,d-r)*norm_hi(x.data()+r,d-r),INF),INF);if(scaled(h)<target)throw std::runtime_error("certificate mismatch");
 ++checks;}
 // Stable ties and catastrophic cancellation.
 std::vector<float> x(32*16),q(16,1);for(size_t i=0;i<32;++i){x[i*16]=0x1p100f;x[i*16+1]=float(i%8);x[i*16+2]=-0x1p100f;}
 Top t{q.data(),x,16,10};for(uint32_t i=0;i<32;++i)t.add(i);std::vector<uint32_t> ids(32);for(uint32_t i=0;i<32;++i)ids[i]=i;std::sort(ids.begin(),ids.end(),[](auto a,auto b){return a%8==b%8?a<b:a%8>b%8;});ids.resize(10);if(t.ids()!=ids)throw std::runtime_error("tie mismatch");
 std::cout<<"oracle_checks="<<checks<<" tie_case=pass exact_comparisons="<<t.exact_calls<<std::endl;
}
int main(int argc,char**argv){check();size_t n=argc>1?std::stoull(argv[1]):100000,d=128,r=16,k=10;std::mt19937 gen(725);std::normal_distribution<float> rnd;std::vector<float>x(n*d);for(auto&v:x)v=rnd(gen)*0.08838835f;
 auto st=Clock::now();Index idx(x,n,d,r,k);std::cout<<"n="<<n<<" d="<<d<<" build_ms="<<std::chrono::duration<double,std::milli>(Clock::now()-st).count()<<" index_bytes="<<n*(r*4+8+1+4)+128*4+idx.brho.size()*(2*r*4+8)<<std::endl;
 for(double drift:{0.,0.05,0.15,0.35,0.75}){std::vector<double>a,b,c;size_t reads=0,ex=0;for(int rep=0;rep<12;++rep){std::vector<float>q(d);q[0]=1;for(size_t j=1;j<r;++j)q[j]=rnd(gen)*0.04f;for(size_t j=r;j<d;++j)q[j]=float(drift)*rnd(gen)/std::sqrt(float(d-r));Result base,opt,block;for(int offset=0;offset<3;++offset){int mode=(rep+offset)%3;auto v=idx.search(q.data(),mode);if(mode==0)base=std::move(v);if(mode==1)opt=std::move(v);if(mode==2)block=std::move(v);}if(base.ids!=opt.ids||base.ids!=block.ids)throw std::runtime_error("topk mismatch");a.push_back(base.ms);b.push_back(opt.ms);c.push_back(block.ms);reads+=block.reads;ex+=block.exact_calls;}
 std::sort(a.begin(),a.end());std::sort(b.begin(),b.end());std::sort(c.begin(),c.end());std::cout<<"residual="<<drift<<" flat_p50_ms="<<(a[5]+a[6])/2<<" filter_p50_ms="<<(b[5]+b[6])/2<<" block_p50_ms="<<(c[5]+c[6])/2<<" mean_reads="<<reads/12.0<<" exact_comparisons="<<ex<<" matches=12"<<std::endl;}
}
