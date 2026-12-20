// Exhaust all nonzero rooted words through order five on the three-cell ring.
// Compare independently computed weights and emitter derivatives, including
// the odd, one-way S->F->A->S excursion.
#define HEN_UPMR
#define CHECK_ONLY
#include "pmr.cpp"
int main(int argc,char** argv){
    L=3; N=2; B=2; g=.45; eps=.6; alpha=argc==2?atof(argv[1]):2;
    init();divdiff_init();
    long visited=0,odd=0;double worst=0;
    for(int a=0;a<3*L;++a) for(int b=a;b<3*L;++b){
        if(a==b&&a>=2*L)continue;
        State c;c.z.assign(3*L,0);c.z[a]++;c.z[b]++;
        RingModel ring(c); Directed sim(ring,1);
        vector<int> z=c.z;
        function<void()> visit=[&]{
            if(z==c.z){
                sim.word=c.word;sim.full_rebuild();sim.refresh_kernel();
                double rho,w=evaluate(c,&rho);
                double err=std::max(abs(w-sim.logW),abs(rho-sim.density()));
                assert(isfinite(err)&&err<1e-9&&sim.closed&&abs(sim.phase()-cplx(1))<1e-12);
                ++visited;odd+=c.word.size()%2;worst=std::max(worst,err);
            }
            if(c.word.size()==5)return;
            for(int t=0;t<J;++t){
                auto [u,v,rate]=hop[t];
                bool ok=z[u] && (v<2*L||!z[v]);
                assert(ok==(abs(ring.amp(t,z.data()))>0));
                if(!ok)continue;
                c.word.push_back(t);--z[u];++z[v];visit();++z[u];--z[v];c.word.pop_back();
            }
        };
        visit();
    }
    divdiff_clear_up();assert(odd>0);
    cout<<"alpha "<<alpha<<" words "<<visited<<" odd "<<odd<<" max_abs "<<worst<<"\n";
}
