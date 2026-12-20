// Sum root occupations exactly for a fixed word using Newton polynomials.
vector<vector<double>> idle;
vector<vector<int>> factors;
vector<int> touch,shift;
vector<double> poly,base,working,tmp;
double totalcharge,site0,weightA,weightF,weightS;
void traceinit(){
 weightS=exp(B*(1-eps));weightA=exp(-B*(2+alpha));weightF=exp(-B*(2-alpha));
 idle.assign(L+1,vector<double>(N+1));idle[0][0]=1;
 for(int j=0;j<L;j++)for(double f:{weightA,weightF})
  for(int r=1;r<=N;r++)idle[0][r]+=f*idle[0][r-1];
 for(int k=1;k<=L;k++)for(int n=0;n<=N;n++)
  idle[k][n]=idle[k-1][n]+(n?weightS*idle[k-1][n-1]:0.);
 factors.resize(2*L);shift.resize(3*L);
}
double coeff(int k,int r){
 if(r<0||k<0)return 0;
 base.assign(idle[k].begin(),idle[k].begin()+r+1);
 tmp.resize(r+1);working.resize(r+1);
 for(int i:touch){
  auto& a=factors[i];double y=i<L?weightA:weightF;
  // Normalize each factor (x+h)/h so the bare occupation product stays in evaluate.
  int d=0;poly.assign(min(r,(int)a.size())+1,0.);poly[0]=1;
  for(int h:a){
   d=min(r,d+1);
   for(int j=d;j>0;j--)poly[j]+=(poly[j]+poly[j-1])*j/h;
  }
  // Horner evaluation in the series yz/(1-yz), truncated at r.
  for(int j=0;j<=r;j++)working[j]=base[j]*poly[d];
  for(int a=d-1;a>=0;a--){
   double u=0;
   for(int j=0;j<=r;j++){
    double old=working[j];
    working[j]=base[j]*poly[a]+u;
    u=(u+old)*y;
   }
  }
  base.swap(working);
 }
 return base[r];
}
double summed(State& c,double *av=nullptr){
 // Reconstruct minimal starting configuration, rejecting atom conflicts.
 fill(shift.begin(),shift.end(),0);c.z.assign(3*L,0);
 int k=L,charge=0;
 for(int label:c.word){
  auto r=hop[label];int u=r.src,v=r.dst;
  shift[u]--;shift[v]++;
  if(-shift[u]>c.z[u]){
   c.z[u]=-shift[u];charge++;
   if(charge>N)return neg;
  }
 }
 for(int i:shift)if(i)return neg;
 // Record the minimal departure factors used in the photon generating functions.
 for(int i:touch)factors[i].clear();
 touch.clear();scratch=c.z;
 for(int label:c.word){
  auto r=hop[label];int u=r.src,v=r.dst;
  if(v>=2*L && scratch[v])return neg;
  if(u<2*L){
   if(factors[u].empty())touch.push_back(u);
   factors[u].push_back(scratch[u]);
  }
  scratch[u]--;scratch[v]++;
 }
 int r=N-charge;
 fill(shift.begin()+2*L,shift.end(),0);
 for(int label:c.word)if(hop[label].dst>=2*L&&!shift[hop[label].dst]++)k--;
 int fixedN=N;N=charge;
 double bare=evaluate(c,av);
 N=fixedN;if(bare==neg)return neg;
 double f=coeff(k,r);
 if(!(f>0&&isfinite(f)))throw runtime_error("spectator coefficient");
 if(av){
  double idleAtoms=k*weightS*coeff(k-1,r-1)/f;
  *av+=idleAtoms;site0=idleAtoms+ns[0];
 }
 return bare+log(f);
}
