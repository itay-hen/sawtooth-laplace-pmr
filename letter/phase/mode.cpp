// t=1 omega=3. L B eps g v2 mu seed warmup bins worms_per_bin init
#include <bits/stdc++.h>
using namespace std;
struct Node { bool plus; int other; double t, x; int dx; };
int main(int argc,char**v){
 assert(argc==12);
 int L=atoi(v[1]); double B=atof(v[2]),eps=atof(v[3]),g=atof(v[4]),v2=atof(v[5]),mu=atof(v[6]);
 long seed=atol(v[7]);int warm=atoi(v[8]),nb=atoi(v[9]),ns=atoi(v[10]),full=atoi(v[11]);
 assert(L>=3 && B>0 && v2>=0 && v2<=2 && g>0 && mu<1);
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
  double act=0;
  if(!v2)act=x;
  else while(x>0){
   double r=Exp(v2);act+=min(r,x);x-=r;
   if(x<=0||v2>=2)break;
   x-=Exp(2-v2);
  }
  if(act==0)return 0;
  poisson_distribution<int> p(act);int right=p(rng);return right-p(rng);
 };
 int half=L/2;
 vector<double> corr(L),dens(L);
 double work=0, totalTime=0;
 double mode=0, integrated=0;
 const double d=1-mu, q=exp(-B*d), f=q/(1-q);
 // primitive of -sum_{l>=0}(tau+l B) exp(-d (tau+l B))
 auto prim=[&](double tau){return exp(-d*tau)*(tau+1/d+B*f)/(d*(1-q));};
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
   double lo=a-cut-(dir<0?moved:0.0);if(lo<0)lo+=B;if(lo<0)lo+=B;
    double hi=lo+moved;
    mode+=0.5*g*g*(hi<=B?prim(lo)-prim(hi):prim(lo)-prim(B)+prim(0)-prim(hi-B));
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
   vector<double> sum(12),hist(3*(4*L+1));mode=work=totalTime=0;fill(dens.begin(),dens.end(),0);fill(corr.begin(),corr.end(),0);
   int nmeas=0;vector<int> spins(L);
   for(int j=0;j<ns;j++){
    worm();
    double n=round((Ta+Tp)/B),w=dx/L;
    int z=min(4*L,(int)n);hist[z]++;hist[z+4*L+1]+=w*w;hist[z+8*L+2]+=Ta/B;
    sum[0]+=n;sum[1]+=n*n;sum[2]+=Ta/B;sum[3]+=Tp/B;sum[4]+=lines;sum[5]+=w;sum[6]+=w*w;
    sum[7]+=n==L; sum[8]+=n<L;sum[9]+=n==0;
    if(j%16==0){
      double t=U()*B; nmeas++;
      for(int k=0;k<L;k++)spins[k]=nAt(k,t);
      for(int k=0;k<L;k++)if(spins[k])for(int r=0;r<L;r++)dens[r]+=spins[(k+r)%L];
    }
   }
   verify();sum[10]=work;sum[11]=totalTime;
   for(double d:sum)cout<<d/ns<<" ";
   for(int r=0;r<=half;r++)cout<<(r? (corr[r]+corr[L-r])/(2*ns) : sum[2]/(L*ns))<<" ";
   for(int r=0;r<=half;r++)cout<<(dens[r]+dens[(L-r)%L])/(2*nmeas*L)<<" ";
   cout<<(f+mode/ns)<<" ";cout<<"\n";
 }
}
