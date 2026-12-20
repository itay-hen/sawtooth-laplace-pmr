// Factorial study. P=0 uses the original moves, P=1 adds a complete redraw,
// P=2 substitutes the redraw for the one-root moves. M=0 ordinary, M=1
// conditional, M=2 records both. All measurements precede any redraw.
#define CHECK_ONLY
#define HEN_UPMR
int policy;
#define TRIAL
#include "pmr.cpp"
#include "heat.hpp"
int main(int argc,char **argv){
 assert(argc==10);
 L=atoi(argv[1]);N=atoi(argv[2]);B=atof(argv[3]);eps=.6;g=.45;alpha=2;
 int seed=atoi(argv[4]),nb=atoi(argv[5]),steps=atoi(argv[6]);policy=atoi(argv[7]);int meas=atoi(argv[8]),period=atoi(argv[9]);
 assert(policy>=0&&policy<=2&&meas>=0&&meas<=2&&steps%64==0&&(period==64||(period==16&&!policy)));
 rng.seed(seed);init();State c;c.z.assign(3*L,0);
 for(int j=0;j<N;j++)c.z[seed%2&&j<L?2*L+j:L+pick(L)]++;
 divdiff_init();RingModel model(c);engine=make_unique<Directed>(model,seed);c.logw=engine->logW;
 cout<<setprecision(15);
 for(int b=-10;b<nb;b++){
  double sm=0,sm2=0,sd=0,sd2=0,sa=0,sa2=0,sq=0,ac=0,prod=0;
  auto t=Clock::now();
  for(int i=0;i<steps;i++){
    ac+=update(c);if((i&8191)==0)engine->audit(c);
    sm+=c.m;sm2+=c.m*c.m;sq+=c.word.size();
    if(i%period==period-1){
     const double raw=engine->density()/L;
     double avg=0;
     if(policy||meas)avg=bath.compute(c,raw*L,policy!=0,meas!=0)/L;
     if(meas!=1){sd+=raw;sd2+=raw*raw;}
     if(meas){sa+=avg;sa2+=avg*avg;prod+=avg*raw;}
    }
  }
  double elapsed=chrono::duration<double>(Clock::now()-t).count();
  int n=steps/period;
  if(b>=0)cout<<b<<" "<<sm/steps<<" "<<sm2/steps<<" "<<sd/n<<" "<<sd2/n<<" "<<sa/n<<" "<<sa2/n<<" "<<sq/steps<<" "<<ac/steps<<" "<<prod/n<<" "<<elapsed<<"\n";
 }
 engine->audit(c);cerr<<setprecision(12)<<"checks "<<engine->checks<<" maxerr "<<engine->maxerr<<" rng "<<rng()<<"\n";
 engine.reset();divdiff_clear_up();
}
