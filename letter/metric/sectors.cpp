// flat family t=1 vertex=3 edge=1+Delta. L B eps g Delta mu seed warmup bins worms_per_bin init
#include <bits/stdc++.h>
using namespace std;
struct Node { bool plus; int other; double t, x; int dx; };
int main(int argc,char**v){
 assert(argc==12);
 int L=atoi(v[1]); double B=atof(v[2]),eps=atof(v[3]),g=atof(v[4]),Delta=atof(v[5]),mu=atof(v[6]);
 long seed=atol(v[7]);int warm=atoi(v[8]),nb=atoi(v[9]),ns=atoi(v[10]),full=atoi(v[11]);
 assert(L>=3 && B>0 && Delta>0 && g>0 && mu<1);
 mt19937_64 rng(seed);
 auto U=[&](){return generate_canonical<double,53>(rng);};
 auto Exp=[&](double rate){return -log(1-U())/rate;};
 auto pick=[&](int n){return uniform_int_distribution<int>(0,n-1)(rng);};
 const double ins=g*g/(2*(1-mu));
 vector<map<double,Node>> events(L); vector<int> base(L,full);
 auto nAt=[&](int i,double t)->int{auto &e=events[i];if(e.empty())return base[i];
   auto it=e.upper_bound(t);if(it==e.begin())it=e.end();return prev(it)->second.plus;};
 long double Ta=full*B*L, Tp=0;
 long long dx=0,lines=0;
 auto walk=[&](double x){
  double act=min(x,Exp(Delta));
  if(act==0)return 0;
  poisson_distribution<int> p(act);int right=p(rng);return right-p(rng);
 };
 int half=L/2;
 vector<double> corr(L),dens(L);
 double work=0, totalTime=0;
 auto worm=[&](){
  int root=pick(L);double cut=B*U();int i=root;double a=cut;
  int dir=nAt(i,a)?1:-1; // forward erases occupation
  events[i].emplace(cut,Node{false,-1,0,0,0});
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
   Ta-=dir*moved; totalTime+=moved;
   if(i!=root){
    double z=(cut-a)*dir;if(z<0)z+=B;
    if(z<moved)corr[(L+i-root)%L]+=.5;
   }
   if(dt>=dist){
    Node target=it->second;
    e.erase(it);if(e.empty())base[i]=(dir==-1);
    if(target.other<0)break;
    // remove photon arc, put mobile head at its absorption
    dx-=target.dx;Tp-=target.x;--lines;
    i=target.other;a=target.t;
    auto k=events[i].find(a);assert(k!=events[i].end() && k->second.plus);
    events[i].erase(k);
    assert(!events[i].empty());
    dir=pick(2)?1:-1;
   }else{
    a+=dir*dt;if(a>=B)a-=B;if(a<0)a+=B;
    if(U()*rate>=ins){dir=-dir;continue;}
    double x=Exp(1-mu); int jump=walk(x);
    double b=fmod(a-x,B);if(b<0)b+=B;
    int j=(i-jump%L+L)%L;
    auto ad=e.emplace(a,Node{true,j,b,x,jump});assert(ad.second);
    dir=nAt(j,b)?1:-1;
    auto bd=events[j].emplace(b,Node{false,i,a,x,jump});assert(bd.second);
    ++lines;dx+=jump;Tp+=x;
    i=j;a=b;
   }
  }
 };
 auto verify=[&](){
    long double T=0; long J=0,M=0;
    for(int i=0;i<L;i++){
      auto &e=events[i];if(e.empty()){T+=base[i]*B;continue;}
      bool prev=e.rbegin()->second.plus;double last=0;
      for(auto &[x,t]:e){assert(t.plus!=prev);if(prev)T+=x-last;last=x;prev=t.plus;
        if(t.plus){M++;T+=t.x;J+=t.dx;}
      }if(prev)T+=B-last;
    }
    assert(M==lines&&J==dx&&dx%L==0&&abs(T-Ta-Tp)<1e-5&&abs(T/B-round(T/B))<1e-7);
 };
 for(int i=0;i<warm;i++)worm();
 verify();
 cout<<setprecision(13);
 for(int bin=0;bin<nb;bin++){
   // Retain the full integer M and W for conditioning on the total sector.
   work=totalTime=0;
   for(int j=0;j<ns;j++){
     worm();
     cout<<llround((Ta+Tp)/B)<<" "<<dx/L<<"\n";
   }
   verify();
 }
}
