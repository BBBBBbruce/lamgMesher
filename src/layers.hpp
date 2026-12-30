// Included by plan.cpp. A uniform 1-to-4 split of the surface can leave
// long thin fans if every new triangle is joined to a distant seed vertex.
// Recognize complete midpoint levels and carry each level one layer into
// the seed. Every edge touching the shell gets a midpoint. Uncut interior
// edges are contracted to their smaller index in a reference red split.
// This gives the same triangular face subdivision from either side.
int uniform_levels(const std::vector<Tri>& coarse,const std::vector<Tri>& target,
                   const Directed& adj,const std::vector<Point>& b,
                   const PointIndex<std::vector<Point>>& index) {
    int levels=0;
    size_t n=target.size();
    while(n>coarse.size() && n%4==0){n/=4;++levels;}
    if(n!=coarse.size() || levels==0)return 0;
    std::vector<Tri> active=coarse;
    for(int lev=0;lev<levels;++lev){
        std::vector<Tri> next;
        next.reserve(active.size()*4);
        for(Tri t:active){
            int m[3];
            for(int k=0;k<3;++k){
                auto p=b[t.v[k]],q=b[t.v[(k+1)%3]];
                m[k]=index.find(mul(plus(p,q),.5));
                if(m[k]<0)return 0;
            }
            for(int k=0;k<3;++k)next.push_back({t.v[k],m[k],m[(k+2)%3]});
            next.push_back({m[0],m[1],m[2]});
        }
        active.swap(next);
    }
    std::vector<unsigned char> seen(target.size());
    for(Tri t:active){
        int id=adj.find(t.v[0],t.v[1]);
        if(id<0||seen[id]||oriented(t)!=oriented(target[id]))return 0;
        seen[id]=1;
    }
    return levels;
}

// Combine exact dyadic weights. Shared points on a seed face carry
// nonzero weights only for the original vertices of that face.
template<class Sample>
Sample average_sample(const Sample& a,const Sample& b) {
    Sample s{};
    int n=0;
    for(auto p:{&a,&b})for(int i=0;i<4;++i)if(p->w[i]>0){
        int k=0;
        while(k<n && s.input.v[k]!=p->input.v[i])++k;
        if(k==n){
            need(n<4,"boundary edge leaves the seed cell");
            s.input.v[n++]=p->input.v[i];
        }
        s.w[k]+=p->w[i]*.5;
    }
    return s;
}

template<class Samples>
bool build_layers(int levels,int nb,int limit,const std::vector<Tet>& original,
                  const std::vector<int>& renumber,const PointIndex<std::vector<Point>>& requested,
                  std::vector<Point>& points,Samples& samples,std::vector<Tet>& cells){
    // A local trial keeps the ordinary patch path available under tight
    // budgets, or when no diagonal passes the numerical orientation test.
    auto x=points;
    auto weights=samples;
    std::vector<Tet> current=original;
    for(auto& t:current)for(auto& v:t.v)v=renumber[v];
    for(int lev=0;lev<levels;++lev){
        size_t count=0;
        for(auto t:current) {
            int k=0;for(int v:t.v)k+=v<nb;
            count+=k==0?1:k==1?4:k==2?7:8;
        }
        if(count>size_t(limit))return false;
        std::vector<Tet> next;
        next.reserve(count);
        std::unordered_map<Key,int> cache;
        cache.reserve(std::min(count,2*current.size()));
        auto split=[&](int a,int b){
            if(a>=nb && b>=nb)return std::min(a,b);
            auto entry=cache.emplace(edge(a,b),-1);
            int& id=entry.first->second;
            if(!entry.second)return id;
            Point p=mul(plus(x[a],x[b]),.5);
            id=(a<nb&&b<nb)?requested.find(p):-1;
            auto w=average_sample(weights[a],weights[b]);
            if(id<0){
                id=int(x.size());
                x.push_back(p);
                weights.push_back(w);
            }else weights[id]=w;
            return id;
        };
        for(auto t:current){
            int k=0;
            for(int v:t.v)k+=v<nb;
            if(!k){next.push_back(t);continue;}
            int mid[4][4]{};
            for(int j=0;j<4;++j)for(int i=0;i<j;++i)
                mid[i][j]=mid[j][i]=split(t.v[i],t.v[j]);
            auto distinct=[](Tet a){
                for(int i=1;i<4;++i)for(int j=0;j<i;++j)if(a.v[i]==a.v[j])return false;
                return true;
            };
            auto shape=[&](Tet a){
                Point p[4];for(int j=0;j<4;++j)p[j]=x[a.v[j]];
                return quality(p);
            };
            const size_t start=next.size();
            for(int i=0;i<4;++i){
                Tet a{};
                for(int j=0;j<4;++j)a.v[j]=i==j?t.v[i]:mid[i][j];
                if(!distinct(a))continue;
                if(!(shape(a)>geometric_floor))return false;
                next.push_back(a);
            }
            // Test all three octahedron diagonals in the same orientation.
            // Skip a collapsed simplex only when it repeats an index.
            double best=geometric_floor;
            int picked=-1;
            Tet inside[4];
            for(int b=1;b<4;++b){
                int c=1+b%3,d=1+(b+1)%3;
                int ring[]={mid[0][c],mid[0][d],mid[b][d],mid[b][c]};
                double score=1;
                int num=0;
                Tet trial[4];
                for(int j=0;j<4;++j){
                    Tet a{mid[0][b],mid[c][d],ring[j],ring[(j+1)%4]};
                    if(!distinct(a))continue;
                    double q=shape(a);
                    if(!(q>best)){score=0;break;}
                    score=std::min(score,q);
                    trial[num++]=a;
                }
                if(score>best && (next.size()-start+num)==size_t(k==1?4:k==2?7:8)){
                    best=score;
                    picked=num;
                    std::copy_n(trial,num,inside);
                }
            }
            if(picked<0)return false;
            next.insert(next.end(),inside,inside+picked);
        }
        if(next.size()!=count)return false;
        current.swap(next);
    }
    points.swap(x);samples.swap(weights);cells.swap(current);
    return true;
}
