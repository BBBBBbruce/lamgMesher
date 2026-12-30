// At a vertex, a face is represented by its other two endpoints and
// one winding bit. Exactly two opposite occurrences must cancel.
// Add the requested shell with reversed orientation for the exterior.
Key arc(int a,int b) { return (edge(a,b)<<1) | Key(a>b); }
void validate(Mesh& m,const Stars& stars,const Lookup& field,const std::vector<int>& hints,
              int nb,const std::vector<Key>& fixed,const std::vector<Tri>& shell,
              long double volume,Options opt) {
    auto& x=m.vertices;
    int nv=int(x.size()),nc=int(m.cells.size());
    std::vector<std::vector<Key>> wanted(nb);
    for (auto t:shell) {
        int j=int(std::min_element(t.v,t.v+3)-t.v);
        wanted[t.v[j]].push_back(arc(t.v[(j+2)%3],t.v[(j+1)%3]));
    }
    // Vertex uniqueness is independent of the adjacency checks.
    PointIndex unique(x);
    int bad=0,long_edges=0,nt=1;
    double worst=1;
    // A fixed order of partial sums keeps diagnostics identical across teams.
    std::vector<long double> sums((nc+255)/256);
#pragma omp parallel num_threads(opt.threads) if(opt.threads>1) reduction(+:bad,long_edges) reduction(min:worst)
    {
#ifdef _OPENMP
#pragma omp single
        nt=omp_get_num_threads();
#endif
        std::vector<Key> link;
        std::vector<int> seen(nv,-1);
#pragma omp for schedule(static)
        for (int b=0;b<int(sums.size());++b) {
            long double partial=0;
            for (int k=b*256;k<std::min(nc,256*(b+1));++k) {
                Point p[4];
                for (int j=0;j<4;++j) p[j]=x[m.cells[k].v[j]].p;
                double q=quality(p);
                if (!(q>1e-10) || !std::isfinite(q)) ++bad;
                worst=std::min(worst,q);
                partial+=det(p);
            }
            sums[b]=partial;
        }
#pragma omp for schedule(dynamic,128)
        for (int i=0;i<nv;++i) {
            link.clear();
            if (i<nb) link.insert(link.end(),wanted[i].begin(),wanted[i].end());
            int hint=hints[i];
            for (int p=stars.begin[i];p<stars.begin[i+1];++p) {
                int id=stars.entries[p],j=id%4;
                auto t=m.cells[id/4];
                // Face opposite i, oriented outwards. The other three
                // outward faces carry the reversed cyclic edges at i.
                int a=t.v[(j+1)%4],b=t.v[(j+2)%4],c=t.v[(j+3)%4];
                if (j%2) std::swap(b,c);
                if (i<a && i<b) link.push_back(arc(b,a));
                if (i<b && i<c) link.push_back(arc(c,b));
                if (i<c && i<a) link.push_back(arc(a,c));
                for (int v:t.v) if (i<v && seen[v]!=i) {
                    seen[v]=i;
                    if (v<nb && fixed_edge(edge(i,v),fixed.data(),int(fixed.size()))) continue;
                    auto mid=midpoint(x[i],x[v]);
                    if (hints[i]>=0 || hints[v]>=0) {
                        mid.h=field.sample(mid.p,hint);
                        if (!(mid.h>0)) { ++bad; continue; }
                    }
                    if (len2(x[i].p,x[v].p)>opt.max_ratio*opt.max_ratio*mid.h*mid.h) ++long_edges;
                }
            }
            std::sort(link.begin(),link.end());
            if (link.size()%2) ++bad;
            for (size_t j=1;j<link.size();j+=2)
                if ((link[j-1]^link[j])!=1 || (j>1 && (link[j-2]>>1)==(link[j]>>1))) ++bad;
        }
    }
    require(!bad,"invalid orientation, surface incidence, quality or field coverage");
    m.stats.volume_drift=double(std::abs(std::accumulate(sums.begin(),sums.end(),0.L)/volume-1));
    require(m.stats.volume_drift<1e-9,"volume changed");
    m.stats.min_quality=worst;
    m.stats.long_interior=long_edges;
    m.stats.host_threads=nt;
}
