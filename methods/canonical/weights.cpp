#define CHECK_ONLY
#define SUMMED
#include "pmr.cpp"
int main(int argc,char**v){
 L=4;N=4;B=3.;alpha=atof(v[1]);eps=.6;g=.45;
 init();traceinit();rng.seed(4722);State c;c.z.assign(3*L,0);c.logw=summed(c);
 set<vector<int>> words;
 // Deliberately include repeated monomials, winding, triangles in either order.
 for(int r=0;r<=12;r++){
  vector<int> t;
  for(int j=0;j<r;j++){t.push_back(3);t.push_back(2);}words.insert(t);
 }
 int stride=J/L;
 vector<int> winding;for(int j=0;j<L;j++)winding.push_back(stride*j);
 words.insert(winding);
 for(int k=0;k<4;k++){vector<int> w={4,5,2};rotate(w.begin(),w.begin()+k%3,w.end());words.insert(w);}
 for(int step=0;step<1000000&&words.size()<130;step++)if(update(c))words.insert(c.word);
 // explicit roots with no multiplicities
 vector<vector<int>> roots;vector<int> z(3*L,0);
 function<void(int,int)> gen=[&](int j,int n){
  if(!n){roots.push_back(z);return;}
  for(int i=j;i<3*L;i++){
   if(i>=2*L&&z[i])continue;
   z[i]++;gen(i,n-1);z[i]--;
  }
 };gen(0,N);
 cout<<setprecision(17);
 double maxrel=0,maxocc=0;
 for(auto &w:words){
  c.word=w;double a=0;double l=summed(c,&a);assert(isfinite(l));
  double tot=0,sg=0;int done=0;
  for(const auto &root:roots){
   c.z=root;double h=0;double t=evaluate(c,&h);if(t==neg)continue;
   tot+=exp(t);sg+=h*exp(t);
   if(done++==0){
    double logp=0;vector<int> x=root;
    for(int r:w){
     auto e=hop[r];logp+=e.lograte+.5*log(x[e.src]*(1.+x[e.dst]));
     x[e.src]--;x[e.dst]++;
    }
    assert(x==root);
    cout<<t-logp<<" "<<h<<" "<<w.size();
    for(int i=0;i<=int(w.size());i++)cout<<" "<<(eps-1)*ns[i]+(2+alpha)*na[i]+(2-alpha)*nf[i]<<" "<<ns[i];
    cout<<"\n";
   }
  }
  maxrel=max(maxrel,abs(tot/exp(l)-1));maxocc=max(maxocc,abs(sg/tot-a));
  assert(abs(tot/exp(l)-1)<1e-10&&abs(sg/tot-a)<1e-10);
 }
 cerr<<"alpha "<<alpha<<" words "<<words.size()<<" roots "<<roots.size()<<" maxRelative "<<maxrel<<" maxAtom "<<maxocc<<"\n";
}
