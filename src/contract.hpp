// Conservative removal of a redundant free point. Each replacement fills
// the original closed star from a neighboring apex, keeping the shell.
struct Candidate { int v=-1, anchor=-1; };
Candidate remove_candidate(const Mesh& m,const Stars& stars,int i,Options opt,int nb) {
    const auto* x=m.vertices.data();
    int candidates[48],n=0,first=stars.begin[i],end=stars.begin[i+1];
    // Cheap rejection. Large stars cost more to retriangulate.
    if(end-first>72)return {};
    double threshold=opt.short_ratio*opt.short_ratio;
    for(int k=first;k<end;++k)for(int j:m.cells[stars.entries[k]/4].v){
        if(j==i || ratio2(x[i],x[j])>=threshold)continue;
        int l=0;while(l<n && candidates[l]!=j)++l;
        if(l==n){if(n==48)return {}; candidates[n++]=j;}
    }
    if(!n)return {};
    double vol=0,q=1,mr=1;
    for(int k=first;k<end;++k)
        mr=std::min(mr,ring_shape(m.cells[stars.entries[k]/4],x,q,vol));
    if(mr<0)return {};
    double best=std::min(mr,.58*.58*.58);
    double min_q=std::min(q,opt.quality*opt.quality);
    Candidate result{};
    for(int b=0;b<n;++b){
        double score=1,trial_q=1,sum=0;
        int anchor=candidates[b];
        for(int k=first;k<end;++k){
            int entry=stars.entries[k];
            auto t=m.cells[entry/4];
            bool touches=false;
            for(int j:t.v)touches|=j==anchor;
            if(touches)continue;
            t.v[entry%4]=anchor;
            if(locked(t,nb)){score=-1;break;}
            score=std::min(score,ring_shape(t,x,trial_q,sum));
            if(score<=best || trial_q<min_q)break;
        }
        if(score<=best || trial_q<min_q || std::abs(sum-vol)>1e-11*vol)continue;
        // Only new diagonals count towards the maximum ratio check.
        bool bad=false;
        for(int k=first;k<end && !bad;++k) {
            auto t=m.cells[stars.entries[k]/4];
            for(int v:t.v)if(v!=i && v!=anchor && ratio2(x[v],x[anchor])>opt.max_ratio*opt.max_ratio) {
                bool exists=false;
                for(int l=first;l<end && !exists;++l) {
                    bool a=false,c=false;
                    for(int j:m.cells[stars.entries[l]/4].v) {
                        a|=j==anchor;c|=j==v;
                    }
                    exists=a&&c;
                }
                if(!exists){bad=true;break;}
            }
        }
        if(!bad){
            best=score;
            result={i,anchor};
        }
    }
    return result;
}
int contract(Mesh& m,const Stars& stars,int nb,Options opt){
    const int n=int(m.vertices.size());
    std::vector<Candidate> proposal(n);
#pragma omp parallel for num_threads(opt.threads) if(opt.threads>1) schedule(dynamic,96)
    for(int i=nb;i<n;++i)
        proposal[i]=remove_candidate(m,stars,i,opt,nb);
    int count=0;
    for(int i=nb;i<n;++i) {
        int a=proposal[i].anchor;
        if(a<0)continue;
        for(int j=stars.begin[i];j<stars.begin[i+1];++j){
            int loc=stars.entries[j];
            auto& t=m.cells[loc/4];
            bool incident=false;
            for(int k:t.v) {proposal[k].anchor=-1;incident|=k==a;}
            if(incident)t.v[0]=-1;
            else t.v[loc%4]=a;
        }
        proposal[i].v=-2;
        ++count;
    }
    if(!count)return 0;
    int target=0;
    for(int i=0;i<n;++i)if(proposal[i].v!=-2) {
        proposal[i].v=target;
        m.vertices[target++]=m.vertices[i];
    }
    m.vertices.resize(target);
    m.cells.erase(std::remove_if(m.cells.begin(),m.cells.end(),[](auto t){return t.v[0]<0;}),m.cells.end());
    for(auto& t:m.cells)for(int& j:t.v)j=proposal[j].v;
    return count;
}
