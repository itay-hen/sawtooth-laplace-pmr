// Flat sawtooth. Integrate the isolated single-arc sector with the UPMR DDState kernel.
// Other photon segments are sampled by stopping an active stochastic walker.
#include <bits/stdc++.h>
#include "../upmr/ddstate.hpp"
using namespace std;
using ld=long double;
struct Arc{int i;double a,t;};
struct Loop{int w=0;double lr=0,T=0;vector<Arc> arcs;};
struct Entry{double z=0,m=0,d=0;};
int main(int argc,char**argv){
 assert(argc==10);
 int L=atoi(argv[1]),N=atoi(argv[2]),seed=atoi(argv[6]),nb=atoi(argv[7]),ns=atoi(argv[8]);
 double B=atof(argv[3]),eps=atof(argv[4]),g=atof(argv[5]),A=(1-eps)*B;
 assert(atoi(argv[9])==2&&L>=3&&N>0&&B>0&&g>0);
 auto start=chrono::steady_clock::now();
 mt19937_64 rng(seed);
 auto U=[&](){return generate_canonical<double,53>(rng);};
 auto pick=[&](int n){return uniform_int_distribution<int>(0,n-1)(rng);};
 // log-derivatives with respect to g^2 and -beta epsilon, before normalization.
 vector<vector<Entry>> F(L+1,vector<Entry>(N+1));
 vector<Entry> P(N+1);P[0].z=1;P[1].z=P[1].d=exp(A);
 F[0][0].z=1;
 for(int j=0;j<L;j++){
  double h=4-2*cos(2*M_PI*j/L);
  for(double e:{0.,h}){
   double x=exp(-B*e);
   for(int n=1;n<=N;n++)F[0][n].z+=x*F[0][n-1].z;
#ifndef RAW
   double u[2]={-B*e,A}; DDState dd;
   if(!dd.build(u,2,0))abort();
   double logdup;dd.add_logs(u+1,1,&logdup);
   double coeff=(e==0?2/h:1-2/h)*B*B*g*g/L;
   double a=coeff*exp(dd.log_value()),b=coeff*exp(logdup);
   for(int w=1;w<=N;w++){
    P[w].z+=a;P[w].m+=a;P[w].d+=b;
    a*=x;b*=x;
   }
#endif
  }
 }
 for(int k=1;k<=L;k++)for(int n=0;n<=N;n++)for(int j=0;j<=n;j++){
  auto &v=F[k][n];auto h=F[k-1][n-j],p=P[j];
  v.z+=h.z*p.z;v.m+=h.m*p.z+h.z*p.m;v.d+=h.d*p.z+h.z*p.d;
 }
 for(auto &row:F)for(auto &v:row){assert(v.z>0&&isfinite(v.z+v.m+v.d));v.m/=v.z;v.d/=v.z;}
 cerr<<setprecision(13)<<"P1 "<<P[1].z<<" "<<P[1].m<<" "<<P[1].d<<" background "<<F[L][N].m<<" "<<F[L][N].d/L<<" setup "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"\n";
 vector<Loop> big,small;
 vector<vector<Arc>> occ(L);vector<int> solo(L),del(L);
 int k=L,n=N,m=0,accept=0;double T=0;
 auto clash=[&](Arc a,Arc b){double u=b.a-a.a;if(u<0)u+=B;return u<a.t||B-u<b.t;};
 auto freeArc=[&](Arc a){for(auto b:occ[a.i])if(clash(a,b))return false;return true;};
 auto add=[&](vector<Loop>& dest,Loop& c){
  n-=c.w;T+=c.T;m+=c.arcs.size();
  for(auto a:c.arcs){
   if(occ[a.i].empty())--k;
   occ[a.i].push_back(a);solo[a.i]+=c.arcs.size()==1;
  }
  dest.push_back(move(c));
 };
 auto removeLoop=[&](vector<Loop>& dest,int i){
  auto &c=dest[i];n+=c.w;T-=c.T;m-=c.arcs.size();
  for(auto a:c.arcs){
   auto& v=occ[a.i];
   auto pos=find_if(v.begin(),v.end(),[&](Arc b){return a.a==b.a;});
   assert(pos!=v.end());*pos=v.back();v.pop_back();
   if(v.empty())++k;
   solo[a.i]-=c.arcs.size()==1;
  }
  swap(c,dest.back());dest.pop_back();
 };
 auto walk=[&](int site,double x){
  // Exponential race at total rate 4, two stop channels and two directed hops.
  while((x+=.25*log1p(-U()))>0){
   int u=pick(4);if(u<2)break;
   site=(site+(u==2?1:L-1))%L;
  }return site;
 };
 auto acceptMH=[&](double lr,int kk,int nn){
  assert(kk>=0&&kk<=L&&nn>=0&&nn<=N);
  if(log(U())>=lr+log(F[kk][nn].z/F[k][n].z))return false;
  ++accept;return true;
 };
 double p=.65;
 auto drawSimple=[&](int i,Loop &c){
  c.w=1+geometric_distribution<int>(p)(rng);if(c.w>n)return false;
  c.T=B*U();Arc a{i,B*U(),c.T};
  if(!freeArc(a)||walk(i,c.w*B-c.T)!=i)return false;
  c.lr=2*log(B*g)+(1-eps)*c.T-log(p)-(c.w-1)*log1p(-p);
  c.arcs.push_back(a);return true;
 };
 auto step=[&](){
  bool birth=pick(2);
#ifndef RAW
  double u=U();int S=small.size();
  if(u<.23){ // pair birth/death
   if(birth){
    int i=pick(L);if(!occ[i].empty())return;
    Loop a,b;if(!drawSimple(i,a)||!drawSimple(i,b)||a.w+b.w>n||clash(a.arcs[0],b.arcs[0]))return;
    if(acceptMH(a.lr+b.lr+log(double(L)/(S+2)),k-1,n-a.w-b.w)){
     add(small,a);add(small,b);
    }
   }else if(S>=2){
    int j=pick(S),i=small[j].arcs[0].i;if(solo[i]!=2||occ[i].size()!=2)return;
    int l=0;while(l==j||small[l].arcs[0].i!=i)l++;
    if(acceptMH(-small[j].lr-small[l].lr+log(double(S)/L),k+1,n+small[j].w+small[l].w)){
     removeLoop(small,max(j,l));removeLoop(small,min(j,l));
    }
   }return;
  }
  if(u<.42){ // one simple loop at an already touched site
   if(birth){
    if(k==L)return;
    // Uniform over occupied sites, with replacement until success
    int i;do{i=pick(L);}while(occ[i].empty());
    Loop a;if(!drawSimple(i,a))return;
    if(acceptMH(a.lr+log(double(L-k)/(S+1)),k,n-a.w))add(small,a);
   }else if(S){
    int j=pick(S),i=small[j].arcs[0].i;if(occ[i].size()==2&&solo[i]==2)return;
    if(acceptMH(-small[j].lr+log(double(S)/(L-k)),k,n+small[j].w))removeLoop(small,j);
   }return;
  }
  const int qmin=2;
#else
  const int qmin=1;
#endif
  int C=big.size();
  if(birth){
   Loop c;c.w=1+geometric_distribution<int>(p)(rng);if(c.w>n)return;
   double s=B*c.w,f=s*g;
   double norm=2*pow(sinh(.5*f),2)-(qmin==2?.5*f*f:0);
   assert(norm>0&&isfinite(norm));
   int q;
   if(f<6){
    double v=U()*norm; q=qmin; double h=q==1?f*f/2:f*f*f*f/24;
    while(v>h){v-=h;++q;h*=f*f/(2.*q*(2*q-1));if(h==0)return;}
   }else{do{q=poisson_distribution<int>(f)(rng);}while(q<2*qmin||q%2);q/=2;}
   vector<double> d(2*q); double tot=0;
   for(double& a:d){a=-log1p(-U());tot+=a;}
   for(double& a:d)a*=s/tot;
   int first=pick(L),site=first,kk=k;double at=U()*B;
   c.arcs.reserve(q);
   for(int r=0;r<q;r++){
    double t=d[2*r],x=d[2*r+1];if(t>=B)return;
    Arc z{site,at,t};if(!freeArc(z))return;
    bool fresh=occ[site].empty();
    for(auto b:c.arcs)if(b.i==site){if(clash(z,b))return;fresh=false;}
    kk-=fresh;c.arcs.push_back(z);c.T+=t;
    site=walk(site,x);at=fmod(at+t+x,B);
   }
   if(site!=first)return;
   c.lr=log(2.*L*norm/(c.w*p))-(c.w-1)*log1p(-p)+(1-eps)*c.T;
   if(acceptMH(c.lr-log(C+1.),kk,n-c.w))add(big,c);
  }else if(C){
   int j=pick(C),kk=k;auto &c=big[j];bool legal=true;
   for(auto a:c.arcs)++del[a.i];
   for(auto a:c.arcs)if(del[a.i]){
    int r=occ[a.i].size()-del[a.i];del[a.i]=0;kk+=!r;
#ifndef RAW
    if(r==1&&solo[a.i])legal=false;
#endif
   }
   if(legal&&acceptMH(log(double(C))-c.lr,kk,n+c.w))removeLoop(big,j);
  }
 };
 cout<<setprecision(13);
 for(int b=-10;b<nb;b++){
  auto t=chrono::steady_clock::now();accept=0;double sm=0,sm2=0,sd=0,sd2=0,sa=0,sb=0,sc=0;
  for(int j=0;j<ns;j++){
   step();auto z=F[k][n];double a=m+z.m,d=(T/B+z.d)/L;
   sm+=a;sm2+=a*a;sd+=d;sd2+=d*d;sa+=big.size();sb+=small.size();sc+=m;
  }
  if(b>=0)cout<<b<<" "<<sm/ns<<" "<<sm2/ns<<" "<<sd/ns<<" "<<sd2/ns<<" "<<sa/ns<<" "<<sb/ns<<" "<<sc/ns<<" "<<1.*accept/ns<<" "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<"\n";
 }
}
