// Constrained vertices cannot move in the quality pass. Never seal a
// new tetrahedron between four such vertices by a topological edit.
inline bool locked(Tet t,int nb) {
    return t.v[0]<nb&&t.v[1]<nb&&t.v[2]<nb&&t.v[3]<nb;
}
struct EdgeRing {
    int b;
    int count;
    int id[4], from[4],to[4];
};
struct Proposal {
    int ids[4],n;
    int a,b,v[4];
    int anchor;
};
Tet fan_tet(const Proposal& p,int which) {
    int j=which/2;
    int a=p.v[p.anchor],b=p.v[(p.anchor+j+1)%p.n],c=p.v[(p.anchor+j+2)%p.n];
    return which%2?Tet{p.b,a,c,b}:Tet{p.a,a,b,c};
}
double ring_shape(Tet t,const Vertex* x,double& q,double& vol) {
    Point p[4];double sum=0,limit=0;
    for(int k=0;k<4;++k) {
        p[k]=x[t.v[k]].p;
        for(int j=0;j<k;++j){double l=len2(p[k],p[j]);sum+=l;limit=std::max(l,limit);}
    }
    double d=det(p);
    if(!(d>0))return -1.;
    q=std::min(q,d*d/(limit*limit*limit));vol+=d;
    return 432*d*d/(sum*sum*sum);
}
bool propose_ring(EdgeRing& r,int a,const Mesh& m,Options opt,Proposal& p,int nb) {
    const int n=r.count;
    if(n<3||n>4)return false;
    int b=r.b;
    auto x=m.vertices.data();
    p.a=a;p.b=b;p.n=n;
    double q=1,mr=1,vol=0;
    for(int j=0;j<n;++j) {
        if(j){
            int k=j;while(k<n&&r.from[k]!=r.to[j-1])++k;
            if(k==n)return false;
            if(k!=j) {
                std::swap(r.from[k],r.from[j]);
                std::swap(r.to[k],r.to[j]);
            }
        }
        mr=std::min(mr,ring_shape(m.cells[r.id[j]],x,q,vol));
        p.v[j]=r.from[j];
        p.ids[j]=r.id[j];
    }
    if(r.to[n-1]!=r.from[0] || mr<=0)return false;
    double old_size=ratio2(x[a],x[b]);
    double min_quality=std::min(q,opt.quality*opt.quality);
    // The same exterior triangles must bound both fans. Reject a flat
    // replacement even when the incident cells are already badly shaped.
    double best=mr;
    p.anchor=-1;
    for(int i=0;i<(n==3?1:2);++i){
        double qnew=1,vnew=0,trial=1;
        int prev=p.anchor; p.anchor=i;
        for(int j=2;j<n-1 && trial>0;++j){
            double l=ratio2(x[p.v[i]],x[p.v[(i+j)%n]]);
            if(l>std::max(opt.max_ratio*opt.max_ratio,old_size) || l<.25)trial=-1;
        }
        for(int j=0;j<2*(n-2)&&trial>best;++j){
            Tet t=fan_tet(p,j);
            if(locked(t,nb)){trial=-1;break;}
            trial=std::min(trial,ring_shape(t,x,qnew,vnew));
        }
        if(trial>best && qnew>=min_quality && std::abs(vol-vnew)<vol*1.e-11)best=trial;
        else p.anchor=prev;
    }
    return p.anchor>=0;
}
int reconnect(Mesh& m,const Stars& stars,Options opt,int nb,std::vector<unsigned char>& changed) {
    int nv=int(m.vertices.size()),nc=int(m.cells.size());
    constexpr int width=256;
    std::vector<std::vector<Proposal>> updates((nv+width-1)/width);
#pragma omp parallel num_threads(opt.threads) if(opt.threads>1)
    {
        std::vector<int> idx(nv,-1);
        std::vector<EdgeRing> rings;
#pragma omp for schedule(dynamic,1)
        for(int z=0;z<int(updates.size());++z){
            for(int a=z*width;a<std::min(nv,(z+1)*width);++a) {
                // A previously rejected edge can change status only if
                // at least one of its incident tetrahedra was updated.
                if(!changed.empty()&&!changed[a])continue;
                rings.clear();
                for(int u=stars.begin[a];u<stars.begin[a+1];++u){
                    int id=stars.entries[u],k=id%4,cell=id/4;
                    auto t=m.cells[cell];
                    int other[3]{t.v[(k+1)%4],t.v[(k+2)%4],t.v[(k+3)%4]};
                    if(k%2)std::swap(other[1],other[2]);
                    for(int j=0;j<3;++j){
                        int b=other[j];
                        if(b<=a||(!changed.empty()&&!changed[b]))continue;
                        if(idx[b]<0){
                            idx[b]=int(rings.size());
                            rings.emplace_back();
                            rings.back().b=b;rings.back().count=0;
                        }
                        auto& r=rings[idx[b]];
                        int n=r.count++;
                        if(n>=4)continue;
                        r.from[n]=other[(j+1)%3];
                        r.to[n]=other[(j+2)%3];
                        r.id[n]=cell;
                    }
                }
                for(auto& r:rings) {
                    idx[r.b]=-1;
                    Proposal p{};
                    if(propose_ring(r,a,m,opt,p,nb))updates[z].push_back(p);
                }
            }
        }
    }
    std::vector<unsigned char> busy(nc);
    changed.assign(nv,0);
    int removed=0,changes=0;
    for(const auto& batch:updates)for(const auto& u:batch) {
        bool clash=false;
        for(int j=0;j<u.n;++j)clash|=busy[u.ids[j]];
        if(clash)continue;
        for(int j=0;j<u.n;++j)busy[u.ids[j]]=1;
        ++changes;
        changed[u.a]=changed[u.b]=1;
        for(int j=0;j<u.n;++j)changed[u.v[j]]=1;
        int nnew=2*(u.n-2);
        for(int j=0;j<nnew;++j){
            Tet t=fan_tet(u,j);
            m.cells[u.ids[j]]=t;
        }
        if(u.n==3){m.cells[u.ids[2]].v[0]=-1;++removed;}
    }
    if(removed)m.cells.erase(std::remove_if(m.cells.begin(),m.cells.end(),[](auto t){return t.v[0]<0;}),m.cells.end());
    return changes;
}
