#include "exactcounts/multinomial.hpp"
#include <chrono>
#include <queue>
#include <unordered_set>
#include <cstdio>
#include <cmath>
using namespace exactcounts;
static double lpmf(const std::vector<int>&x,const std::vector<double>&lp,int n){
  double s=std::lgamma(n+1.0); for(size_t i=0;i<x.size();++i) s+=x[i]*lp[i]-std::lgamma(x[i]+1.0); return s;}
struct H{size_t operator()(const std::vector<int>&v)const{size_t h=1469598103934665603ull;for(int a:v){h^=(size_t)a+0x9e3779b97f4a7c15ull;h*=1099511628211ull;}return h;}};
int main(int argc,char**argv){
  int n=atoi(argv[1]); double eps=atof(argv[2]); int k=argc-3; std::vector<double>p; for(int i=0;i<k;++i)p.push_back(atof(argv[3+i]));
  double sp=0; for(double v:p)sp+=v; for(double&v:p)v/=sp;
  auto t0=std::chrono::steady_clock::now();
  auto r=multinomial::high_mass(p,n,eps,400000000);
  auto t1=std::chrono::steady_clock::now();
  size_t N=r.prob.size();
  // greedy best-first: pop the most probable outcome, push its neighbours x + e_i - e_j
  std::vector<double> lp(k); for(int i=0;i<k;++i) lp[i]=std::log(p[i]);
  std::vector<int> x0(k); int s=0; for(int i=0;i<k;++i){x0[i]=(int)std::floor(n*p[i]); s+=x0[i];} for(int i=0;s<n;i=(i+1)%k){x0[i]++;s++;}
  // climb to the mode
  bool moved=true; double l0=lpmf(x0,lp,n);
  while(moved){moved=false; for(int i=0;i<k;++i)for(int j=0;j<k;++j) if(i!=j&&x0[j]>0){auto y=x0;y[i]++;y[j]--;double l=lpmf(y,lp,n); if(l>l0+1e-12){x0=y;l0=l;moved=true;}}}
  typedef std::pair<double,std::vector<int>> E;
  std::priority_queue<E> q; std::unordered_set<std::vector<int>,H> seen; seen.reserve(4*N);
  q.push({l0,x0}); seen.insert(x0); double mass=0; size_t cnt=0;
  while(!q.empty() && mass < 1-eps){ auto e=q.top(); q.pop(); mass+=std::exp(e.first); ++cnt;
    for(int i=0;i<k;++i)for(int j=0;j<k;++j) if(i!=j&&e.second[j]>0){auto y=e.second;y[i]++;y[j]--; if(seen.insert(y).second) q.push({lpmf(y,lp,n),y});}}
  auto t2=std::chrono::steady_clock::now();
  double a=std::chrono::duration<double>(t1-t0).count(), b=std::chrono::duration<double>(t2-t1).count();
  printf("k=%d n=%d eps=%g  ours: %zu outcomes %.3fs (%.0f ns/outcome, %d passes)  greedy: %zu outcomes %.3fs (%.0f ns/outcome), ratio %.1f\n",k,n,eps,N,a,1e9*a/N,r.passes,cnt,b,1e9*b/cnt,b/a);
}
