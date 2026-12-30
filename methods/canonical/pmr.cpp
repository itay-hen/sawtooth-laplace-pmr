// Directed sawtooth PMR on occupation states (no photon contractions).
// g++ -std=c++17 -O3 -march=native pmr.cpp -o pmr
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <vector>
#include <map>
#include <set>
#include <memory>
#include <functional>
#include <array>
#include <cstring>
#ifdef PMR_V37
#include "closed_proposal.hpp"
#ifdef SUMMED
#error "Closed occupation proposals require explicit roots"
#endif
#endif
#ifdef HEN_UPMR
#include "../upmr/sampler.hpp"
#endif
using namespace std;
using Clock=chrono::steady_clock;
const double neg=-numeric_limits<double>::infinity();
mt19937_64 rng;
double U(){return generate_canonical<double,53>(rng);}
int pick(int n){return uniform_int_distribution<int>(0,n-1)(rng);}
struct State{
 vector<int> z,word;
 double logw=neg;
 int m=0;
};
struct Hop{int src,dst; double lograte;};
int L,N,J; // J = alphabet size
double B,eps,g,alpha;
vector<Hop> hop;
vector<double> logx,inv,logfact;
vector<int> scratch,ns,na,nf,counts;
vector<double> h,dh,X;
vector<int> truncTable;
long long nde=0;
void reserveq(int q){
 while(int(inv.size())<=q){
  int j=inv.size();inv.push_back(j?1./j:0);logx.push_back(j?log(j):neg);
  logfact.push_back(j?logfact[j-1]+logx.back():0);
 }
}
// k beyond this has Poisson(mean) upper tail below 2e-16 by Chernoff.
int cutoff(int mean){
 if(mean==0)return 0;
 while((int)truncTable.size()<=mean){
  double a=truncTable.size();
  int k=std::max(1,(int)a);
  while(a>0&&(-a+k*(1+log(a/k)))>-37)++k;
  truncTable.push_back(k);
 }
 return truncTable[mean];
}
// Divide by the common exp(-beta*N); energies are shifted by -1 per excitation.
// Return log weight and optionally d log(D_q)/d(-beta*eps) at fixed shifts.
double evaluate(State& c,double *av=nullptr){
 int q=c.word.size();scratch=c.z;ns.resize(q+1);na.resize(q+1);nf.resize(q+1);
 int s=accumulate(c.z.begin()+2*L,c.z.end(),0),a=accumulate(c.z.begin(),c.z.begin()+L,0);
 double lo=1e30,hi=-1e30;double logp=0;c.m=0;
 X.resize(q+1);
 for(int i=0;;i++){
  ns[i]=s;na[i]=a;nf[i]=N-s-a;
  double e=(eps-1)*s+(2+alpha)*a+(2-alpha)*nf[i];
  X[i]=e;lo=std::min(e,lo);hi=std::max(e,hi);
  if(i==q)break;
  auto r=hop[c.word[i]];
  int u=r.src,v=r.dst;
  if(!scratch[u]||(v>=2*L&&scratch[v]))return neg;
  // On a closed string the product of square roots equals
  // the product of all pre-hop source occupancies.
  logp+=r.lograte+logx[scratch[u]];
  scratch[u]--;scratch[v]++;
  s+=(v>=2*L)-(u>=2*L);a+=(v<L)-(u<L);c.m+=v>=2*L;
 }
 if(scratch!=c.z)return neg;
 ++nde;
 double ymax=(hi-lo)*B;
 int K=cutoff((int)ceil(ymax));
 reserveq(q+K+1);
 double base=logp+q*log(B)-logfact[q]-B*hi;
 if(K==0){
  if(av)*av=accumulate(ns.begin(),ns.end(),0.)/(q+1);
  return base;
 }
 h.assign(K+1,0.);h[0]=1;
 if(av)dh.assign(K+1,0.);
 for(int i=0;i<=q;i++){
  double x=B*(hi-X[i]); // nonnegative shifted exponential argument
  if(av){
   double d=ns[i];
   for(int k=1;k<=K;k++){
    dh[k]+=(x*dh[k-1]+d*h[k-1])*inv[q+k];
    h[k]+=x*h[k-1]*inv[q+k];
   }
  }else if(x!=0){
   double v=1;
   for(int k=1;k<=K;k++){v=h[k]+x*v*inv[q+k];h[k]=v;}
  }
 }
 double sum=accumulate(h.begin(),h.end(),0.);
 if(!isfinite(sum))throw runtime_error("DD overflow: increase floating range");
 if(av)*av=accumulate(dh.begin(),dh.end(),0.)/sum;
 return base+log(sum);
}
// The PMR shift labels act modulo N+1 on photon digits and modulo 2
// on atom digits. Forbidden transfers have zero diagonal amplitude.
void init(){
 assert(L>=3&&N>0&&B>0&&alpha>0&&alpha<=2&&g>0);
 reserveq(N+5);
 auto add=[](int a,int b,double h){hop.push_back({a,b,log(h)});};
 for(int i=0;i<L;i++){
  int j=(i+1)%L;
  add(i,j,1);add(j,i,1);add(i,2*L+i,g);add(2*L+i,i,g);
  add(2*L+i,L+i,g);add(L+i,i,alpha);if(alpha<2)add(i,L+i,2-alpha);
 }
 J=hop.size();counts.resize(J);
}
#ifdef SUMMED
#include "trace.hpp"
#ifdef FACTOR
#include "factor.hpp"
#define score factored
#else
#define score summed
#endif
#else
#define score evaluate
#endif
#ifdef HEN_UPMR
#include "directed.hpp"
#ifdef ROOT_HEAT
#include "heat.hpp"
#endif
#endif
int kind[9]={},success[9]={};
State y;
#ifdef PMR_V37
// The actual alphabet is directed. Complete inverse labels only in the
// auxiliary proposal and reject them before entering the native scorer.
long v37_trials=0,v37_changes=0;
bool collective(State& c){
    static auto moves=[](){
        pmr37::List dims(3*L,-(N+1));
        for(int i=2*L;i<3*L;++i) dims[i]=-2;
        vector<pmr37::Shift> shifts;
        for(auto t:hop) shifts.push_back({{t.src,-1},{t.dst,1}});
        return make_unique<pmr37::Proposal>(dims,shifts);
    }();
    ++v37_trials;
    y.z=c.z; y.word=c.word;
    double ratio;
    if(!moves->draw(y.z,y.word,rng(),ratio)) return false;
    if(accumulate(y.z.begin(),y.z.end(),0)!=N) return false;
    reserveq(int(y.word.size())+N+2);
#ifdef HEN_UPMR
    // Type 8 retraces a whole root and word using the directed DD state.
    if(!engine->attempt(y,8,0,ratio,log(U()))) return false;
#else
    y.logw=score(y);
    if(!(log(U())<ratio+y.logw-c.logw)) return false;
#endif
    swap(y,c); ++v37_changes; return true;
}
#endif
bool update(State& c){
#ifdef PMR_V37
 if(U()<.125)return collective(c);
#endif
 int q=c.word.size(),stride=J/L;double ratio=0;
 double u=U();int type,rotation=0;
#ifdef TRIAL
 if(policy==2)u=.21+.79*u;
#elif defined(SUMMED) || defined(ROOT_HEAT)
 u=.21+.79*u;
#endif
 y.z=c.z;y.word=c.word;
 if(u<.21){
  type=0;
  int i=pick(3*L),j=pick(3*L);
  // symmetric mixture of global, same-cell and atom/frozen transfers
  double h=U();
  if(h<.32){i=pick(L)+L;j=i+L;if(pick(2))swap(i,j);}
  else if(h<.58)j=i%L+L*pick(3);
  if(i==j||!y.z[i]||(j>=2*L&&y.z[j]))return false;
  --y.z[i];++y.z[j];
 }else if(u<.29){
  type=1;if(q<2)return false;
  int r=1+pick(q-1);rotation=r;
  for(int j=0;j<r;j++){auto e=hop[c.word[j]];y.z[e.src]--;y.z[e.dst]++;}
  rotate(y.word.begin(),y.word.begin()+r,y.word.end());
 }else if(u<.38){
  type=2;if(q<2)return false;
  int i=pick(q),j=pick(q);
  if(i==j||c.word[i]==c.word[j])return false;
  swap(y.word[i],y.word[j]);
 }else if(u<.46){
  type=3;
  // Replace an emission S->A by S->F plus F->A at an arbitrary slot.
  int i=pick(L)*stride;int a=i+3,b=i+4,d=i+5;
  auto cnt=[&](int l){return int(count(c.word.begin(),c.word.end(),l));};
  auto locate=[&](int l,int n){int k=pick(n);for(int j=0;j<q;j++)if(c.word[j]==l&&!k--)return j;abort();};
  if(pick(2)){
   int t=cnt(a);if(!t)return false;
   y.word[locate(a,t)]=b;int pos=pick(q+1);y.word.insert(y.word.begin()+pos,d);
   ratio=log(double(t)*(q+1)/((cnt(b)+1.)*(cnt(d)+1.)));
  }else{
   int nb=cnt(b),nd=cnt(d);if(!nb||!nd)return false;
   y.word[locate(b,nb)]=a;int pos=locate(d,nd);y.word.erase(y.word.begin()+pos);
   ratio=log(double(nb)*nd/((cnt(a)+1.)*q));
  }
 }else if(u<.999){
  // Distinct labels. Any injection into final slots, inverse picks
  // one occurrence of each label. Choice probabilities are state independent.
  int cell=pick(L),s=stride*cell;
  vector<int> labels;double v=U();
  if(v<.245){labels={s,s+1};type=4;}
  else if(v<.585){labels={s+2,s+3};type=5;}
  else if(v<.99){
   if(alpha<2&&pick(3)==0)labels={s+5,s+6};
   else labels={s+2,s+4,s+5};
   type=6;
  }else{
   type=7;int dir=pick(2);for(int i=0;i<L;i++)labels.push_back(stride*i+dir);
  }
  bool add=pick(2);int r=labels.size();if(!add&&q<r)return false;
  // sequential insertions label a unique random embedding
  for(int l:labels){
   int n=count(y.word.begin(),y.word.end(),l);
   if(add){
    int j=pick(y.word.size()+1);ratio+=log((y.word.size()+1.)/(n+1.));
    y.word.insert(y.word.begin()+j,l);
   }else{
    if(!n)return false;
    int a=pick(n);auto it=y.word.begin();while(*it!=l||a--!=0)++it;
    ratio+=log(double(n)/y.word.size());
    y.word.erase(it);
   }
  }
 }else{
  // Rare independence move for full support: multinomial roots + iid labels.
  type=8;y.z.assign(3*L,0);
  #ifndef SUMMED
  for(int j=0;j<N;j++){int k=pick(3*L);if(k>=2*L&&y.z[k])return false;y.z[k]++;}
  #endif
  int r=geometric_distribution<int>(.4)(rng);
  y.word.resize(r);for(int&j:y.word)j=pick(J);
  ratio=(q-r)*log(.6/J);
  #ifndef SUMMED
  for(int i=0;i<3*L;i++)ratio+=logfact[y.z[i]]-logfact[c.z[i]];
  #endif
 }
 kind[type]++;
 #ifdef HEN_UPMR
 if(!engine->attempt(y,type,rotation,ratio,log(U())))return false;
 swap(y,c);success[type]++;return true;
 #else
 y.logw=score(y);
 if(log(U())<ratio+y.logw-c.logw){swap(y,c);success[type]++;return true;}
 return false;
 #endif
}
#ifndef CHECK_ONLY
int main(int argc,char**v){
 assert(argc==10);L=atoi(v[1]);N=atoi(v[2]);B=atof(v[3]);eps=atof(v[4]);g=atof(v[5]);int seed=atoi(v[6]),nb=atoi(v[7]),ns=atoi(v[8]);alpha=atof(v[9]);
 rng.seed(seed);init();
 State c;c.z.assign(3*L,0);
 for(int j=0;j<N;j++) {
  int i=(seed%2&&j<L)?2*L+j:L+pick(L);c.z[i]++;
 }
 #ifdef SUMMED
 traceinit();
 #endif
 #ifdef HEN_UPMR
 divdiff_init(); RingModel model(c);
 engine=make_unique<Directed>(model,seed); c.logw=engine->logW;
 #else
 c.logw=score(c);
 #endif
 cout<<setprecision(12);
 auto start=Clock::now();
 for(int b=-10;b<nb;b++){
  double m=0,m2=0,rho=0,rho2=0,seam=0,zero=0,order=0,ac=0;
  int nobs=0;auto t=Clock::now();
  for(int i=0;i<ns;i++){
   ac+=update(c);
   #ifdef HEN_UPMR
   if((i&8191)==0)engine->audit(c);
   #endif
   m+=c.m;m2+=c.m*c.m;order+=c.word.size();zero+=!c.m;
   #ifdef ROOT_HEAT
   if(i%64==63){
   #else
   if(i%16==15){
   #endif
    #ifdef HEN_UPMR
    #ifdef ROOT_HEAT
    double a=bath.draw(c),w=engine->logW;
    #else
    double a=engine->density(),w=engine->logW;
    #endif
    ::ns.resize(1);::ns[0]=accumulate(c.z.begin()+2*L,c.z.end(),0);
    #else
    double a=0,w=score(c,&a);
    #endif
    assert(abs(c.logw-w)<1e-8);a/=L;nobs++;
    rho+=a;rho2+=a*a;
    #ifdef SUMMED
    seam+=site0/L;
    #else
    seam+=double(::ns[0])/L;
    #endif
   }
  }
  if(b>=0)cout<<b<<" "<<m/ns<<" "<<m2/ns<<" "<<rho/nobs<<" "<<rho2/nobs<<" "<<seam/nobs<<" "<<zero/ns<<" "<<order/ns<<" "<<ac/ns<<" "<<chrono::duration<double>(Clock::now()-t).count()<<"\n";
 }
 #ifdef HEN_UPMR
 engine->audit(c);
 cerr<<setprecision(12)<<"checks "<<engine->checks<<" maxerr "<<engine->maxerr<<" shifts "<<engine->dds_shift<<" edits "<<engine->dds_upd<<" rebuilds "<<engine->dds_rebuild<<" fallback "<<engine->dds_fallback<<" ";
 engine.reset();divdiff_clear_up();
 #endif
#ifdef PMR_V37
 cerr<<"v37 "<<v37_changes<<"/"<<v37_trials<<" ";
#endif
 cerr<<"seconds "<<chrono::duration<double>(Clock::now()-start).count()<<" dd "<<nde;
 for(int i=0;i<9;i++)cerr<<" "<<success[i]<<"/"<<kind[i];cerr<<"\n";
}
#endif
