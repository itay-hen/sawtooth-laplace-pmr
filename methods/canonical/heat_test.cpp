// Compare the conditional estimator and normalization with sums over all roots.
#define HEN_UPMR
#define ROOT_HEAT
#define CHECK_ONLY
#include "pmr.cpp"
int main(){
 L=3; N=4; B=2; eps=.6; alpha=2; g=.45; rng.seed(56603);
 init();divdiff_init();
 State c;c.z.assign(3*L,0);c.z[L]=N;
 RingModel ring(c);engine=make_unique<Directed>(ring,2);
 set<vector<int>> words;
 vector<int> disp(3*L),path;
 function<void()> visit=[&]{
  if(all_of(disp.begin(),disp.end(),[](int a){return !a;}))words.insert(path);
  if(path.size()==4)return;
  for(int i=0;i<J;i++){
   auto a=hop[i];++disp[a.dst];--disp[a.src];path.push_back(i);
   visit();path.pop_back();--disp[a.dst];++disp[a.src];
  }
 };
 visit();
 for(int z=0;z<8;z++){
  c.word.clear();
  for(int b=0;b<z+2;b++){c.word.push_back(0);c.word.push_back(1);}
  words.insert(c.word);
 }
 vector<vector<int>> roots;
 c.z.assign(3*L,0);
 function<void(int,int)> rootlist=[&](int j,int n){
  if(!n){roots.push_back(c.z);return;}
  for(int l=j;l<3*L;l++)if(l<2*L||!c.z[l]){
   c.z[l]++;rootlist(l,n-1);c.z[l]--;
  }
 };
 rootlist(0,N);
 double worst=0;int cnt=0;
 for(auto &w:words){
  double z=0,occ=0;
  c.word=w;
  vector<int> good;
  for(auto &x:roots){
   c.z=x;double a=0;double b=evaluate(c,&a);
   if(b==neg)continue;
   z+=exp(b);occ+=a*exp(b);good=x;
  }
  if(z==0)continue;
  c.z=good;auto &e=*engine;e.root=c.z;e.word=w;e.full_rebuild();e.refresh_kernel();
  double a=bath.draw(c);
  State minimal=c;minimal.z=bath.minroot;
  double err=std::max(abs(a-occ/z),abs(evaluate(minimal)+log(bath.table.back())-log(z)));
  assert(err<1e-9);worst=std::max(err,worst);cnt++;
  e.audit(c);
 }
 cout<<cnt<<" distinct valid words, "<<roots.size()<<" roots, worst absolute error "<<worst<<"\n";
 engine.reset();divdiff_clear_up();
}
