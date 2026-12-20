// Fixed-number gas of directed atom-photon cycles. t=1, v=sqrt(2), omega=3.
#include <bits/stdc++.h>
using namespace std;
using ld=long double;
struct Arc{int i;double a,b;};
struct Cycle{int w,q,cross; double T,lr; vector<Arc> arcs;};
int main(int argc,char**v){
 assert(argc==10);int L=atoi(v[1]), N=atoi(v[2]);double B=atof(v[3]),eps=atof(v[4]),g=atof(v[5]);
 int seed=atoi(v[6]),nb=atoi(v[7]),ns=atoi(v[8]);double p=atof(v[9]);
 mt19937_64 rng(seed);
 auto U=[&](){return generate_canonical<double,53>(rng);};
 auto pick=[&](int n){return uniform_int_distribution<int>(0,n-1)(rng);};
 // F, common shift 1
 vector<vector<ld>> F(L+1,vector<ld>(N+1)); F[0][0]=1;
 for(int j=0;j<L;j++)for(double e:{0.,4.-2*cos(2*acos(-1.)*j/L)}){
  ld x=expl(-B*e);for(int n=1;n<=N;n++)F[0][n]+=x*F[0][n-1];
 }
 ld e=expl(-B*(eps-1));
 for(int k=1;k<=L;k++)for(int n=0;n<=N;n++)F[k][n]=F[k-1][n]+(n?e*F[k-1][n-1]:0);
 assert(isfinite(F[L][N]));
 // Uniformization: after m ticks, active mass <=2^-m.
 const int M=110;
 vector<array<double,M>> H(L);
 vector<double> active(L),frozen(L),b(L);active[0]=1;
 for(int m=0;m<M;m++){
  for(int j=0;j<L;j++){
   H[j][m]=frozen[j]+active[j]; frozen[j]+=.5*active[j];
   b[j]=.25*(active[(j+L-1)%L]+active[(j+1)%L]);
  }active.swap(b);
 }
 auto K=[&](int j,double x){
  double a=4*x;
  if(a>155)return H[j].back();
  double pm=exp(-a),y=0;auto& row=H[j];
  for(int m=0;m<M-1;m++){
   y+=pm*(row[m]-row.back());pm*=a/(m+1);
   if(m>a && pm<1e-19)break;
  }
  double z=y+row.back();
  if(z<1e-9){
   // avoid cancellation with the asymptote
   ld pr=expl(-a),sum=0;
   for(int m=0;m<450;m++){sum+=pr*row[min(m,M-1)];pr*=a/(m+1);}
   return double(sum);
  }return z;
 };
 vector<Cycle> gas;vector<vector<Arc>> occ(L);
 auto covers=[](Arc a,double t){return a.a<a.b?(a.a<=t&&t<a.b):(t>=a.a||t<a.b);};
 auto clash=[&](Arc a,Arc b){return covers(a,b.a)||covers(b,a.a);};
 int k=L,n=N,m=0,cross=0,accept=0;double T=0;
 vector<int> counts(L);
 auto step=[&](){
  if(U()<.5){
   int w=1+geometric_distribution<int>(p)(rng);if(w>n)return;
   double s=w*B,f=s*g; int q=0;
   if(f<2){
    double u=U()*2*sinh(f*.5)*sinh(f*.5),t=.5*f*f;q=1;
    while(u>t&&q<20){u-=t;q++;t*=f*f/(2*q*(2*q-1));}
   }else{do{q=poisson_distribution<int>(f)(rng);}while(!q||q%2);q/=2;}
   Cycle c{w,q,0,0,0,{}}; c.arcs.reserve(q);
   vector<double> d(2*q);double tot=0;
   for(double& a:d){a=exponential_distribution<double>(1)(rng);tot+=a;}
   for(double& a:d)a*=s/tot;
   int first=pick(L),site=first,kk=k;double a=U()*B,inv=0;
   for(int h=0;h<q;h++){
    double t=d[2*h],x=d[2*h+1];if(t>=B)return;
    double b=a+t;if(b>=B)b-=B;
    Arc z{site,a,b};bool fresh=occ[site].empty();
    for(auto y:occ[site])if(clash(z,y))return;
    for(auto y:c.arcs)if(y.i==site){if(clash(z,y))return;fresh=false;}
    kk-=fresh;c.arcs.push_back(z);c.T+=t;
    int next=first;
    if(h+1<q){
     double r=min(x,exponential_distribution<double>(2)(rng));
     int l=poisson_distribution<int>(r)(rng),rr=poisson_distribution<int>(r)(rng);
     next=(L+site+(rr-l)%L)%L;
    }
    c.cross+=next!=site;
    double y=K(abs(site-next),x);if(!(y>0))return;
    inv+=1/y;site=next;a=fmod(b+x,B);
   }
   c.lr=log(1.*L*q/(w*p*inv))+f+2*log(-expm1(-f))-(w-1)*log1p(-p)+(1-eps)*c.T;
   if(log(U())<c.lr+logl(F[kk][n-w]/F[k][n])-log(gas.size()+1.)){
    k=kk;n-=w;m+=q;cross+=c.cross;T+=c.T;accept++;
    for(auto z:c.arcs)occ[z.i].push_back(z);gas.push_back(move(c));
   }
  }else if(!gas.empty()){
   int idx=pick(gas.size());auto& c=gas[idx];int kk=k;
   for(auto a:c.arcs)if(++counts[a.i]==(int)occ[a.i].size())kk++;
   for(auto a:c.arcs)counts[a.i]=0;
   if(log(U())<log(gas.size())-c.lr+logl(F[kk][n+c.w]/F[k][n])){
    k=kk;n+=c.w;m-=c.q;cross-=c.cross;T-=c.T;accept++;
    for(auto z:c.arcs){auto& o=occ[z.i];auto it=find_if(o.begin(),o.end(),[&](Arc b){return z.a==b.a;});assert(it!=o.end());*it=o.back();o.pop_back();}
    swap(c,gas.back());gas.pop_back();
   }
  }
 };
 cout<<setprecision(12);
 for(int i=-10;i<nb;i++){
  auto t0=chrono::steady_clock::now();accept=0;double atom2=0,pairs=0,sq=0,nonlocal=0,atom=0,empty=0,cycles=0;
  for(int j=0;j<ns;j++){
   step();pairs+=m;sq+=m*m;nonlocal+=cross;empty+=!m;cycles+=gas.size();
   double aa=T/B+(n&&k?k*e*F[k-1][n-1]/F[k][n]:0); atom+=aa;atom2+=aa*aa;
  }
  if(i>=0)cout<<i<<" "<<pairs/ns<<" "<<sq/ns<<" "<<atom/ns/L<<" "<<atom2/ns/L/L<<" "<<nonlocal/ns<<" "<<empty/ns<<" "<<cycles/ns<<" "<<1.*accept/ns<<" "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"\n";
 }
}
