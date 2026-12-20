// Adapter for the fixed-number non-Hermitian ring. The upstream model, sampler,
// and DDState carry the physical states, amplitudes, and weights throughout.
// Only the directed proposal mixture and its random stream are shared with pmr.
struct RingModel : Model {
    explicit RingModel(const State& c) {
        directed_ring=true;
        root0=c.z;
        for(int i=0;i<3*L;++i) {
            const bool spin=i>=2*L;
            comps.push_back(spin?Comp{'S',2,0,.5}:Comp{'B',0,N,.5});
            // Scale energies by five and inverse temperature by 1/5. On the
            // benchmark grid all diagonal energies and their differences are integers.
            double e=5*(spin ? eps-1 : i<L ? 2+alpha : 2-alpha);
            if(std::abs(e-std::round(e))>1e-12) die("use epsilon and alpha on the 0.2 grid");
            rawH.push_back({std::round(e),{{spin?O_KET:O_NB,i,1,1}},"energy"});
        }
        for(auto h:hop){
            int a=h.src,b=h.dst;
            double weight=5*exp(h.lograte);
            if(!(weight>1e-12 && isfinite(weight))) die("invalid or near-zero rate");
            rawH.push_back({-weight,{{b<2*L?O_BD:O_SP,b},{a<2*L?O_B:O_SM,a}},"hop"});
        }
        finalize();
        if(labels.size()!=hop.size()) die("merged transfer labels");
        // Every diagonal term is onsite and linear in occupation.
        for(auto h:hop) de.push_back(rawH[h.dst].coef.real()-rawH[h.src].coef.real());
    }
};
struct Directed : Sampler {
    long calls=0, checks=0;
    double maxerr=0;
    vector<double> nodes, logs;
    explicit Directed(const Model& m,int seed): Sampler(m,B/5.,seed){
#ifdef REBUILD_OPITZ
        use_dds=false;
#endif
        refresh_kernel();
    }
    bool attempt(State& t,int type,int rotation,double ratio,double draw){
        ++calls;
        const int id=MV_SUB;
        const long start=acc[id];
        // Always use the same variate as the reference, even if the weight
        // is zero or the move is certain. This allows trajectory comparisons.
        log_uniform=draw;
        if(type==0){
            propose_root(t.z,id);
        }else if(type==1){
            rerooted(rotation,false);
            s_mode=4;sk=rotation;
            logAmp2=logAmp;phAmp2=phAmp;amp_ready=true;
            double lg=kprop({En.front()},{En[rotation]},En2);
            finish(t.z,lg,0,id,true);
        }else if(type==8){
            word2=t.word;
            if(!trace(t.z,word2,S2,En2,A2)||!closed_of(S2,word2.size()))return false;
            closed2=true;dft2=0;
            double lg=kprop(En,En2,En2);
            finish(t.z,lg,ratio,id,true);
        }else{
            word2=t.word;
            int a=0,b=q(),c=word2.size();
            while(a<b&&a<c&&word[a]==word2[a])++a;
            while(b>a&&c>a&&word[b-1]==word2[c-1]){--b;--c;}
            // If the edit changes the spin occupation at either boundary,
            // the whole changed interval must be replayed. Legal labels in
            // the unchanged suffix have a unique inverse on their support.
            propose_window(a,b,c,ratio,id);
        }
        if(acc[id]==start)return false;
        t.logw=logW;t.m=0;
        for(int j:word)t.m+=hop[j].dst>=2*L;
        return true;
    }
    double density(){
        int n=q()+1;
        if(dstale){if(!dds_build(DS,En)) die("measurement exceeds tested DDState range");dstale=false;}
        if(!DS.valid)die("invalid divided-difference state");
        nodes.resize(n);logs.resize(n);
        for(int k=0;k<n;++k)nodes[k]=-beta*En[k];
        DS.add_logs(nodes.data(),n,logs.data());
        double out=0,sum=0;
        int spins=accumulate(root.begin()+2*L,root.end(),0);
        for(int k=0;k<n;++k){
            double p=exp(logs[k]-logG);
            sum+=p;out+=p*spins;
            if(k<q()){auto e=hop[word[k]];spins+=(e.dst>=2*L)-(e.src>=2*L);}
        }
        if(!isfinite(sum)||abs(sum-1)>1e-8)die("inconsistent DD gradient");
        return out;
    }
    void audit(State& t){
        ++checks;
        if(t.z!=root||t.word!=word||!closed||accumulate(root.begin(),root.end(),0)!=N
          ||abs(phase()-cplx(1))>1e-10) die("state or sign");
        double occ=0,reference=evaluate(t,&occ);
        double err=std::max({abs(logW-reference),abs(occ-density()),check()});
        if(!isfinite(reference)||!isfinite(err)||err>1e-8)die("independent weight, occupation or state mismatch");
        maxerr=std::max(maxerr,err);refresh_kernel();
    }
};
unique_ptr<Directed> engine;
