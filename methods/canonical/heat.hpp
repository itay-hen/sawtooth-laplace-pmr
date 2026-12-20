// Fixed-word Gibbs sampler of the root. Uses all direct UPMR amplitudes.
struct RootBath{
 struct Row{int i;double y;bool geometric;vector<double> p;};
 vector<vector<int>> h;
 vector<Row> rows;
 vector<double> table;
 vector<int> minroot,d;
 int s=0;
 double draw(State &c){return compute(c,engine->density(),true,true);}
 double compute(State &c,double input,bool redraw,bool average){
  auto &e=*engine;
  h.resize(2*L);for(auto &x:h)x.clear();
  d.assign(3*L,0);minroot=d;
  for(int v:c.word){
   auto a=hop[v];--d[a.src];++d[a.dst];
   minroot[a.src]=std::max(minroot[a.src],-d[a.src]);
  }
  d=minroot;
  for(int v:c.word){
   auto a=hop[v];
   if(a.src<2*L)h[a.src].push_back(d[a.src]);else d[a.src]=2;
   if(a.src<2*L)--d[a.src];
   if(a.dst<2*L)++d[a.dst];
  }
  int r=N-accumulate(minroot.begin(),minroot.end(),0);
  assert(r>=0);int stride=r+1;
  rows.clear();
  for(int i=0;i<2*L;i++){
   double y=exp(-B*(i<L?2+alpha:2-alpha));
   auto &a=h[i];sort(a.begin(),a.end());
   for(int j=0;j<=(int)a.size();j++)rows.push_back({i,y,true,{}});
   if(a.size()<2||r==0||a.back()==(int)a.size())continue;
   vector<double> p(1,1.);
   for(int j=0;j<(int)a.size();j++){
    int f=a[j],cap=std::min(r,j+2-f);assert(f>0&&cap>=0);
    p.resize(cap+1);
    for(int l=cap;l>0;--l)p[l]=((f+l)*p[l]+(j+2-f-l)*y*p[l-1])/f;
   }
   rows.push_back({i,y,false,move(p)});
  }
  int k=0,old=0;
  double w=exp(B*(1-eps));
  for(int i=2*L;i<3*L;i++)if(d[i]!=2){
   rows.push_back({i,w,false,{}});++k;old+=c.z[i];
  }
  table.resize((rows.size()+1)*stride);
  fill_n(table.data(),stride,0.);table[0]=1;
  double *a=table.data();
  for(auto &v:rows){
   double *b=a+stride;b[0]=1;
   if(v.geometric){
    for(int j=1;j<=r;j++)b[j]=a[j]+v.y*b[j-1];
   }else if(v.p.empty()){
    for(int j=1;j<=r;j++)b[j]=a[j]+v.y*a[j-1];
   }else{
    copy_n(a,stride,b);
    for(int j=1;j<(int)v.p.size();j++)for(int l=j;l<=r;l++)b[l]+=a[l-j]*v.p[j];
   }
   a=b;
  }
  assert(a[r]>0&&isfinite(a[r]));
  double rho=average? input-old+((r&&k)?k*w*a[r-1-stride]/a[r]:0.):input;
  if(!redraw)return rho;
  c.z=minroot;
  for(int l=int(rows.size())-1;l>=0&&r;--l){
   auto &v=rows[l];double *b=a-stride;
   if(v.geometric){
    while(r&&U()*a[r]<v.y*a[r-1]){++c.z[v.i];--r;}
   }else if(v.p.empty()){
    if(U()*a[r]<v.y*b[r-1]){++c.z[v.i];--r;}
   }else{
    double z=U()*a[r];int j=0;
    while(j<r&&j+1<(int)v.p.size()&&(z-=v.p[j]*b[r-j])>0)++j;
    c.z[v.i]+=j;r-=j;
   }
   a=b;
  }
  assert(!r);
  double shift=e.m.E(c.z.data())-e.En.front();
  for(int i=0;i<3*L;i++)d[i]=c.z[i]-e.root[i];
  for(int t=0;t<=e.q();t++){
   int *state=e.S.data()+size_t(t)*e.nc;
   for(int i=0;i<e.nc;i++)state[i]+=d[i];
   e.En[t]+=shift;
   if(t<e.q())e.A[t]=e.m.amp(e.word[t],state);
  }
  e.root=c.z;
  e.amp_sums(e.A,e.logAmp,e.phAmp);
  e.logG-=e.beta*shift;
  if(!e.dstale){e.DS.sig-=e.beta*shift;e.DS.xmax_ok-=e.beta*shift;}
  e.kstale=true;
  c.logw=e.logW=e.logW_of(e.logAmp,e.logG,e.q(),true,0);
  return rho;
 }
} bath;
