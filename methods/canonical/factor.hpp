// Marginalize free occupations and exact DD shuffles on disjoint cell sets.
// A uniformly random shuffle is retained as a proposal coordinate only.
map<tuple<int,int,int>,vector<double>> memo;
map<vector<int>,pair<double,double>> ddmemo;
vector<int> parent_cell;
vector<State> parts;
int rep(int i){return i==parent_cell[i]?i:(parent_cell[i]=rep(parent_cell[i]));}
double factored(State& c,double *av=nullptr){
 int q=c.word.size();
 if(!q){
  c.m=0;c.z.assign(3*L,0);
  if(av)*av=site0=L*weightS*idle[L-1][N-1]/idle[L][N];
  return log(idle[L][N]);
 }
 int k=L,charge=0;reserveq(q+1);parts.resize(L);parent_cell.resize(L);
 iota(parent_cell.begin(),parent_cell.end(),0);
 c.z.assign(3*L,0);fill(shift.begin(),shift.end(),0);
 for(int l:c.word){
  int a=hop[l].src,b=hop[l].dst;
  if(a<L&&b<L)parent_cell[rep(a)]=rep(b);
  shift[b]++;shift[a]--;
  if(c.z[a]<-shift[a]){c.z[a]++;if(++charge>N)return neg;}
 }
 for(int r:shift)if(r)return neg;
 for(int j:touch)factors[j].clear();
 touch.clear();
 scratch=c.z;c.m=0;
 for(int l:c.word){
  int a=hop[l].src,b=hop[l].dst;
  if(b>=2*L){
   if(scratch[b])return neg;
   if(!shift[b]++)k--;
   c.m++;
  }
  if(a<2*L){
   if(factors[a].empty())touch.push_back(a);
   factors[a].push_back(scratch[a]);
  }
  scratch[a]--;scratch[b]++;
 }
 // Factor each photon series as a positive numerator times a pole.
 int da=0,df=0;int r=N-charge;
 poly.assign(1,1.);
 for(int i:touch){
  auto& t=factors[i];
  if(i<L)da+=t.size();else df+=t.size();
  if(t.size()==1||r==0)continue;
  sort(t.begin(),t.end());
  if(t.back()==(int)t.size())continue; // sorted 1,2,..,d
  double y=i<L?weightA:weightF;
  tmp.assign(1,1.);
  for(int d=0;d<(int)t.size();d++){
   int f=t[d];int n=min(r,d+2-f); // max degree d+1-maxHeight
   assert(n>=0);
   tmp.resize(n+1);
   for(int j=n;j>=1;j--)
    tmp[j]=((f+j)*tmp[j]+(d+2-j-f)*y*tmp[j-1])/f;
  }
  int size0=poly.size(),cap=min(r+1,(int)(size0+tmp.size()-1));
  poly.resize(cap);
  for(int j=size0-1;j>=0;j--)for(int h=1;h<(int)tmp.size()&&j+h<cap;h++)
   poly[j+h]+=poly[j]*tmp[h];
 }
 if(memo.size()>50000)memo.clear();
 auto CF=[&](int k,int r){
  if(k<0||r<0)return 0.;
  auto& a=memo[{k,da,df}];
  if(a.empty()){
   a=idle[k];
   for(int j=0;j<da+df;j++){
    double w=j<da?weightA:weightF;
    for(int h=1;h<=N;h++)a[h]+=w*a[h-1];
   }
  }
  double s=0;
  for(int j=0;j<(int)poly.size()&&j<=r;j++)s+=a[r-j]*poly[j];
  return s;
 };
 double f=CF(k,r);assert(f>0&&isfinite(f));
 double value=log(f)-logfact[q];
 if(av){*av=k*weightS*CF(k-1,r-1)/f;site0=*av+accumulate(c.z.begin()+2*L,c.z.end(),0);}
 for(auto& p:parts)p.word.clear();
 for(int l:c.word)parts[rep(hop[l].src%L)].word.push_back(l);
 if(ddmemo.size()>50000)ddmemo.clear();
 for(int i=0;i<L;i++)if(!parts[i].word.empty()){
  State& p=parts[i];
  auto it=ddmemo.find(p.word);
  if(it==ddmemo.end()){
   int n=0;p.z.assign(3*L,0);
   for(int j=0;j<3*L;j++)if(rep(j%L)==i){p.z[j]=c.z[j];n+=c.z[j];}
   double atoms=0;int save=N;N=n;double w=evaluate(p,&atoms);N=save;
   if(w==neg)return neg;
   it=ddmemo.emplace(p.word,make_pair(w+logfact[p.word.size()],atoms)).first;
  }
  value+=it->second.first;if(av)*av+=it->second.second;
 }
 return value;
}
