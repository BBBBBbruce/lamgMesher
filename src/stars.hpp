// Vertex-to-cell incidence. A link stores 4 * cell ID + local corner.
// Reuse the allocation across topology changes. Disjoint input ranges
// retain exactly the serial ordering in each star.
struct Stars {
    std::vector<int> begin;
    std::unique_ptr<int[]> entries,counts;
    int capacity=0;
    size_t scratch=0;
    void reset(const Mesh& m,int threads){
        int nv=int(m.vertices.size()),nc=int(m.cells.size());
        begin.resize(nv+1);
        if(nc>capacity){entries.reset(new int[4*nc]);capacity=nc;}
        int team=1;
#ifdef _OPENMP
        if(nc>=12000)team=threads;
#else
        (void)threads;
#endif
        int stride=(nv+15)/16*16;
        // Avoid a large thread-multiplied histogram for enormous inputs.
        team=std::min(team,std::max(1,32000000/stride));
        size_t required=size_t(team)*stride;
        if(scratch<required){counts.reset(new int[required]);scratch=required;}
        int bad=0;
#pragma omp parallel num_threads(team) if(team>1) reduction(+:bad)
        {
#ifdef _OPENMP
            int rank=omp_get_thread_num(),nt=omp_get_num_threads();
#else
            int rank=0,nt=1;
#endif
            int* local=counts.get()+rank*stride;
            std::fill_n(local,nv,0);
            int first=int(1LL*nc*rank/nt),last=int(1LL*nc*(rank+1)/nt);
            for(int i=first;i<last;++i)for(int v:m.cells[i].v){
                if(unsigned(v)>=unsigned(nv)){++bad;continue;}
                ++local[v];
            }
#pragma omp barrier
#pragma omp for schedule(static)
            for(int i=0;i<nv;++i){
                int count=0;
                // A row stores the relative write position in its star.
                // Compute the exclusive rank while summing the counts.
                for(int k=0;k<nt;++k){
                    auto& slot=counts[k*stride+i];
                    int local_count=slot;
                    slot=count;
                    count+=local_count;
                }
                begin[i+1]=count;
                if(!count)++bad;
            }
#pragma omp single
            {
                begin[0]=0;
                std::partial_sum(begin.begin(),begin.end(),begin.begin());
            }
            for(int i=first;i<last;++i)for(int j=0;j<4;++j){
                int v=m.cells[i].v[j];
                if(unsigned(v)<unsigned(nv))entries[begin[v]+local[v]++]=4*i+j;
            }
        }
        require(!bad,"invalid volume index or unused vertex");
    }
};
