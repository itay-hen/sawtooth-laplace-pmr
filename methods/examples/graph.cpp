// Positive, continuous-time grand-canonical sampler. See README.md.
// stdin: vertices edges flags, beta epsilon g Omega mu, edge list, rest rates.
// argv: seed warmup bins worms-per-bin initial-spin (0 or 1).
#include <bits/stdc++.h>
using namespace std;
struct Node {bool plus; int other; double t,x;};
int main(int argc,char**v){
 assert(argc==6);
 int L,m,p;
 double B,eps,g,Omega,mu;
 cin>>L>>m>>p>>B>>eps>>g>>Omega>>mu;
 assert(L>=2 && B>0 && g>0 && mu<Omega);
 vector<vector<pair<int,double>>> neighbors(L);
 vector<double> degree(L),r(p),nu(p);
 for(int k=0;k<m;k++){
   int a,b;double t;cin>>a>>b>>t;
   assert(t>0 && a>=0 && a<L && b>=0 && b<L && a!=b);
   neighbors[a].push_back({b,t});neighbors[b].push_back({a,t});
   degree[a]+=t;degree[b]+=t;
 }
 double R=0;
 for(int i=0;i<p;i++){cin>>r[i]>>nu[i];assert(r[i]>=0 && nu[i]>=0); R+=r[i];}
 assert(cin);
 long seed=atol(v[1]);int warm=atoi(v[2]),nb=atoi(v[3]),ns=atoi(v[4]),full=atoi(v[5]);
 mt19937_64 rng(seed);
 auto U=[&](){return generate_canonical<double,53>(rng);};
 auto Exp=[&](double rate){return -log(1-U())/rate;};
 auto pick=[&](int n){return uniform_int_distribution<int>(0,n-1)(rng);};
 const double ins=g*g/(2*(Omega-mu));
 vector<map<double,Node>> events(L); vector<int> base(L,full);
 auto nAt=[&](int i,double t)->int{auto &e=events[i];if(e.empty())return base[i];
   auto it=e.upper_bound(t);if(it==e.begin())it=e.end();return prev(it)->second.plus;};
 long double Ta=full*B*L, Tp=0;
 long long lines=0;
 // Starting at an absorption, draw the source using K(x)^T = K(x).
 auto walk=[&](int i,double x){
   for(;;){
     double rate=degree[i]+R;assert(rate>0);
     x-=Exp(rate);if(x<=0)return i;
     double b=rate*U();
     if(b<degree[i]){
       int target=neighbors[i].back().first;
       for(auto [j,t]:neighbors[i])if((b-=t)<0){target=j;break;}
       i=target;
     }else{
       b-=degree[i]; int l=0;
       while(l+1<p && b>=r[l]){b-=r[l];l++;}
       assert(l<p);
       if(nu[l]==0)return i;
       x-=Exp(nu[l]); if(x<=0)return i;
     }
   }
 };
 double work=0;
 auto worm=[&](){
  int root=pick(L);double cut=B*U();int i=root;double a=cut;
  int dir=nAt(i,a)?1:-1; // forward erases occupation
  events[i].emplace(cut,Node{false,-1,0,0});
  for(;;){
   work++;
   auto &e=events[i];assert(!e.empty());
   auto it=e.lower_bound(a);
   if(dir>0){it=e.upper_bound(a);if(it==e.end())it=e.begin();}
   else {if(it==e.begin())it=e.end();--it;}
   assert(!it->second.plus);
   double dist=(it->first-a)*dir; if(dist<=0)dist+=B;
   double rate=ins+max(0.,dir*(mu-eps));
   double dt=Exp(rate);
   double moved=min(dt,dist);
   Ta-=dir*moved;
   if(dt>=dist){
    Node target=it->second;
    e.erase(it);if(e.empty())base[i]=(dir==-1);
    if(target.other<0)break;
    // remove photon arc, put mobile head at its absorption
    Tp-=target.x;--lines;
    i=target.other;a=target.t;
    auto k=events[i].find(a);assert(k!=events[i].end() && k->second.plus);
    events[i].erase(k);
    assert(!events[i].empty());
    dir=pick(2)?1:-1;
   }else{
    a+=dir*dt;if(a>=B)a-=B;if(a<0)a+=B;
    if(U()*rate>=ins){dir=-dir;continue;}
    double x=Exp(Omega-mu); int j=walk(i,x);
    double b=fmod(a-x,B);if(b<0)b+=B;
    
    auto ad=e.emplace(a,Node{true,j,b,x});assert(ad.second);
    dir=nAt(j,b)?1:-1;
    auto bd=events[j].emplace(b,Node{false,i,a,x});assert(bd.second);
    ++lines;Tp+=x;
    i=j;a=b;
   }
  }
 };
 auto verify=[&](){
    long double T=0; long M=0;
    for(int i=0;i<L;i++){
      auto &e=events[i];if(e.empty()){T+=base[i]*B;continue;}
      bool prev=e.rbegin()->second.plus;double last=0;
      for(auto &[x,t]:e){assert(t.plus!=prev);if(prev)T+=x-last;last=x;prev=t.plus;
        if(t.plus){M++;T+=t.x;}
      }if(prev)T+=B-last;
    }
    assert(M==lines&&abs(T-Ta-Tp)<1e-5&&abs(T/B-round(T/B))<1e-7);
 };
 for(int i=0;i<warm;i++)worm();
 verify();
 cout<<setprecision(13);
 for(int bin=0;bin<nb;bin++){
   work=0;
   long double density=0,second=0,atoms=0,order=0;
   for(int j=0;j<ns;j++){
     worm(); double n=round((Ta+Tp)/B);
     density+=n;second+=n*n;atoms+=Ta/B;order+=lines;
   }
   verify();
   cout<<density/ns<<" "<<second/ns<<" "<<atoms/ns<<" "<<order/ns<<" "<<work/ns<<"\n";
 }
}
