#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <vector>
#include <immintrin.h>
using namespace std;
using U=uint32_t;
size_t off(size_t i){return i*(i-1)/2;}
struct Input{vector<int>s;int w,n,k;};
void direct(const Input& x,vector<U>&o,bool simd){
 int k=x.k,n=x.n,stride=(k+31)/32*32;vector<int16_t> h(size_t(n)*stride);
 for(int t=0;t<x.w;t++)h[x.s[t]]++;
 for(int i=1;i<n;i++){auto p=h.data()+size_t(i)*stride;copy_n(p-stride,stride,p);--p[x.s[i-1]];++p[x.s[i+x.w-1]];}
 for(int i=1;i<n;i++)for(int j=0;j<i;j++){auto a=h.data()+size_t(i)*stride,b=h.data()+size_t(j)*stride;U d=0;
 if(simd&&k>=32){__m512i v=_mm512_setzero_si512(),one=_mm512_set1_epi16(1);for(int c=0;c<stride;c+=32){auto z=_mm512_abs_epi16(_mm512_sub_epi16(_mm512_loadu_si512(a+c),_mm512_loadu_si512(b+c)));v=_mm512_add_epi32(v,_mm512_madd_epi16(z,one));}d=_mm512_reduce_add_epi32(v);}
 else for(int c=0;c<k;c++)d+=abs(int(a[c])-b[c]);
 o[off(i)+j]=d;}
}
void delta(const Input&x,vector<U>&o){
 fill(o.begin(),o.end(),0);vector<int> h(x.k);vector<vector<vector<int>>> f(x.k);
 for(int t=0;t<x.w;t++)h[x.s[t]]++;
 auto flip=[&](int k,int t,int i){auto &v=f[k];if(int(v.size())<=t)v.resize(t+1);v[t].push_back(i);};
 for(int i=1;i<x.n;i++){int a=x.s[i-1],b=x.s[i+x.w-1];if(a==b)continue;flip(a,h[a],i);--h[a];++h[b];flip(b,h[b],i);}
 for(auto& cat:f)for(auto& v:cat)for(size_t a=0;a<v.size();a++){size_t r=off(v[a]);o[r]+=a%2?-1u:1u;for(size_t b=0;b<a;b++)o[r+v[b]]+=(a%2==b%2?-2u:2u);}
 for(int i=1;i<x.n;i++){auto r=off(i),p=off(i-1);U run=0;for(int j=0;j<i-1;j++){run+=o[r+j];o[r+j]=run+o[p+j];}o[r+i-1]+=run;}
}
void row(const Input&x,vector<U>&o){vector<int>diff(x.k);for(int i=1;i<x.n;i++){fill(diff.begin(),diff.end(),0);int dist=0;for(int j=i;j>0;j--){int a=x.s[j+x.w-1],b=x.s[j-1];int da=diff[a]--;dist+=da<=0?1:-1;int db=diff[b]++;dist+=db>=0?1:-1;o[off(i)+j-1]=dist;}}}
int main(){int N,K,W;if(!(cin>>N>>K>>W)||N<2||K<1||W<1||W>=N||W>32767)return 1;Input x{{},W,N-W+1,K};x.s.resize(N);for(int&i:x.s)if(!(cin>>i)||i<0||i>=K)return 1;
 vector<U>ref(off(x.n)),o(ref.size());direct(x,ref,false);
 for(int m=1;m<4;m++){if(m==1)direct(x,o,true);if(m==2)delta(x,o);if(m==3)row(x,o);if(o!=ref){cerr<<"mismatch "<<m<<endl;return 2;}}
 vector<vector<double>> times(4);int reps=2;
 for(int r=0;r<7;r++)for(int q=0;q<4;q++){int m=(r+q)%4;auto t=chrono::steady_clock::now();for(int rep=0;rep<reps;rep++){if(m<2)direct(x,o,m==1);if(m==2)delta(x,o);if(m==3)row(x,o);asm volatile(""::"g"(o.data()):"memory");}times[m].push_back(chrono::duration<double,milli>(chrono::steady_clock::now()-t).count()/reps);}
 cout<<"{\"window\":"<<W<<",\"versions\":"<<x.n<<",\"categories\":"<<K<<",\"pairs\":"<<o.size();
 const char* names[]={"scalar_ms","avx512_ms","delta_ms","row_ms"};for(int m=0;m<4;m++){auto&t=times[m];sort(t.begin(),t.end());cout<<",\""<<names[m]<<"\":"<<t[3];}cout<<",\"equal\":true}"<<endl;
}