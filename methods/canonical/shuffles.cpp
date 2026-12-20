#define CHECK_ONLY
#define FACTOR
#define SUMMED
#include "pmr.cpp"
// Compare the pooled order average with explicit sums over all interleavings.
int main(int argc,char**v){
 L=4;N=6;B=2.1;alpha=atof(v[1]);eps=.6;g=.45;init();traceinit();
 rng.seed(8901);State c;c.z.assign(3*L,0);c.logw=factored(c);int stride=J/L;
 set<vector<int>> words;
 for(int i=0;i<1000000 && words.size()<300;i++){
  if(!update(c)||c.word.empty()||c.word.size()>10)continue;
  factored(c);
  int cnt=0;
  for(auto&p:parts)cnt+=!p.word.empty();
  if(cnt==2)words.insert(c.word);
 }
 double gap=0,g2=0,g3=0;long long terms=0;
 for(auto& w:words){
  c.word=w;double aa=0,s=factored(c,&aa);
  vector<vector<int>> pieces;for(auto&p:parts)if(p.word.size())pieces.push_back(p.word);
  State d;double z=0,y=0;int n=0;
  function<void(int,int)> dfs=[&](int i,int j){
   if(i+j==(int)w.size()){
    double a=0;double wt=exp(summed(d,&a));z+=wt;y+=a*wt;n++;return;
   }
   if(i<(int)pieces[0].size()){d.word.push_back(pieces[0][i]);dfs(i+1,j);d.word.pop_back();}
   if(j<(int)pieces[1].size()){d.word.push_back(pieces[1][j]);dfs(i,j+1);d.word.pop_back();}
  };
  dfs(0,0);
  terms+=n;gap=max(gap,abs(n*exp(s)/z-1));g2=max(g2,abs(y/z-aa));
 }
 for(int i=0;i<10000;i++){
  update(c);if(c.word.empty())continue;
  double av,local=factored(c,&av);
  int cnt=0;for(auto&p:parts)cnt+=!p.word.empty();
  if(cnt==1)g3=max(g3,abs(local-summed(c)));
 }
 cout<<"alpha "<<alpha<<" words "<<words.size()<<" terms "<<terms<<" maxRel "<<gap<<" atomError "<<g2<<" singleLogError "<<g3<<"\n";
 assert(words.size()==300&&max({g3,gap,g2})<1.e-10);
}
