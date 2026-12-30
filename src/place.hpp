#pragma once
#include "field.hpp"

namespace lamg::detail {
#ifdef __CUDACC__
#define LM_MOVE __host__ __device__ inline
#else
#define LM_MOVE inline
#endif
struct MoveMesh { Vertex* vertices; const Tet* cells; };
struct MoveStars { const int* begin; const int* entries; };
LM_MOVE double smaller(double a,double b){return b<a?b:a;}
LM_MOVE double larger(double a,double b){return a<b?b:a;}

// A CPU worker handles one star. On CUDA its incident cells and the
// point-location candidates are distributed across one warp. The warp
// folds contributions in the same order as the scalar reference.
#ifdef __CUDA_ARCH__
constexpr int width=32;
LM_MOVE int lane(){return int(threadIdx.x&31);}
LM_MOVE bool unanimous(bool yes){return __all_sync(0xffffffffu,yes)!=0;}
LM_MOVE double take(double x,int j){return __shfl_sync(0xffffffffu,x,j);}
LM_MOVE double locate(const Lookup& f,Point p,int& hint){
    if(hint>=0){double a=f.at(p,hint);if(a>0)return a;}
    int k=f.lattice.key(p);
    for(unsigned b=f.offsets[k];b<f.offsets[k+1];b+=32){
        unsigned q=b+lane();
        int id=q<f.offsets[k+1]?f.cells[q]:-1;
        double value=id<0?-1.:f.at(p,id);
        unsigned mask=__ballot_sync(0xffffffffu,value>0);
        if(mask){
            int first=__ffs(mask)-1;
            hint=__shfl_sync(0xffffffffu,id,first);
            return take(value,first);
        }
    }
    return -1;
}
#else
constexpr int width=1;
LM_MOVE int lane(){return 0;}
LM_MOVE bool unanimous(bool yes){return yes;}
LM_MOVE double take(double x,int){return x;}
LM_MOVE double locate(const Lookup& f,Point p,int& hint){return f.sample(p,hint);}
#endif

LM_MOVE bool move_to(MoveMesh m,int i,Point p,const Lookup& field,int& hint){
    double h=locate(field,p,hint);
    if(!(h>0))return false;
    if(lane()==0)m.vertices[i]={p,h};
    return true;
}

// Targeted projection for the lower shape tail. A guarded gradient step
// maximizes the most poorly shaped incident cell and preserves orientation.
// Most trial ratios are well above the required floor. Only use a
// product to certify a separated pass. Borderline cases, nonfinite
// products and the subnormal range keep the original binary64 quotient.
// separated(a,b,t) is a sufficient condition for round(a/b) > t with positive b.
LM_MOVE bool separated(double a,double b,double t) {
    double p=b*t;
    return p>1.e-260 && p<1.e260 && t>1.e-260 && a>p*(1.+1.e-12);
}
LM_MOVE bool below(double a,double b,double t){
    return !separated(a,b,t) && a/b<t;
}
LM_MOVE bool no_gain(double a,double b,double t){
    return !separated(a,b,t) && a/b<=t;
}
struct Shape {
    double sine=1,ratio=1,guard=1;
    int worst_angle=-1;
    // For edge ij, the sine of the corresponding dihedral angle is
    // det * edge_length / (area_normal_1 * area_normal_2).
    template<bool trial=false>
    LM_MOVE bool update(const Point* v,double d,int index) {
        Point u=sub(v[1],v[0]),w=sub(v[2],v[0]),y=sub(v[3],v[0]);
        Point a=cross(sub(v[2],v[1]),sub(v[3],v[1])),b=cross(w,y),c=cross(y,u),e=cross(u,w);
        double areas[]={dot(a,a),dot(b,b),dot(c,c),dot(e,e)};
        double ss=0,maxl=0;
        for(int j=0;j<3;++j) {
            int i=j+1,k=(j+1)%3+1,l=(j+2)%3+1;
            double len1=len2(v[0],v[i]),len2_=len2(v[k],v[l]);
            double n1=d*d*len1,n2=d*d*len2_,s1=areas[k]*areas[l],s2=areas[0]*areas[i];
            if constexpr(trial) {
                if(no_gain(n1,s1,sine) || no_gain(n2,s2,sine))return false;
            } else {
                double sin1=n1/s1,sin2=n2/s2;
                if(sin1<sine) {sine=sin1;worst_angle=index*6+2*j;}
                if(sin2<sine) {sine=sin2;worst_angle=index*6+2*j+1;}
            }
            maxl=larger(maxl,larger(len1,len2_));
            ss+=len1+len2_;
        }
        if constexpr(trial)
            return !below(d*d,maxl*maxl*maxl,guard) && !below(432*d*d,ss*ss*ss,ratio);
        guard=smaller(guard,d*d/(maxl*maxl*maxl));
        ratio=smaller(ratio,432*d*d/(ss*ss*ss));
        return true;
    }
};
LM_MOVE Point dlogarea(Point p,Point u,Point v){
    Point a=sub(p,u),e=sub(v,u);
    Point r=sub(a,mul(e,dot(a,e)/dot(e,e)));
    return mul(r,1./dot(r,r));
}
LM_MOVE Point dlogsin(const Point* v,int angle) {
    auto n=cross(sub(v[2],v[1]),sub(v[3],v[1]));
    Point g=mul(n,1./dot(n,sub(v[0],v[1])));
    int j=angle/2;
    Point i=j==0?v[1]:j==1?v[2]:v[3];
    Point k=j==0?v[2]:j==1?v[3]:v[1];
    Point l=j==0?v[3]:j==1?v[1]:v[2];
    if(angle%2==1)return sub(g,dlogarea(v[0],k,l));
    g=plus(g,mul(sub(v[0],i),1./len2(v[0],i)));
    return sub(sub(g,dlogarea(v[0],i,k)),dlogarea(v[0],i,l));
}
LM_MOVE void incident(Point* p,int link,MoveMesh m){
    const auto& t=m.cells[link/4];int j=link%4;
    p[0]=m.vertices[t.v[j]].p;
    p[1]=m.vertices[t.v[(j+1)%4]].p;
    p[2]=m.vertices[t.v[(j+2)%4]].p;
    p[3]=m.vertices[t.v[(j+3)%4]].p;
    if(j%2){Point tmp=p[2];p[2]=p[3];p[3]=tmp;}
}
LM_MOVE bool polish(MoveMesh m,MoveStars s,int i,const Lookup& field,int& hint,double floor,double angle){
    Vertex v=m.vertices[i];
    Shape before;
    for(int k=s.begin[i]+lane();k<s.begin[i+1];k+=width) {
        Point p[4];incident(p,s.entries[k],m);
        before.update(p,det(p),k-s.begin[i]);
    }
#ifdef __CUDA_ARCH__
    for(int off=16;off;off/=2){
        double a=__shfl_xor_sync(0xffffffffu,before.sine,off);
        int id=__shfl_xor_sync(0xffffffffu,before.worst_angle,off);
        if(a<before.sine || (a==before.sine && id<before.worst_angle)){
            before.sine=a;
            before.worst_angle=id;
        }
        before.guard=smaller(before.guard,__shfl_xor_sync(0xffffffffu,before.guard,off));
        before.ratio=smaller(before.ratio,__shfl_xor_sync(0xffffffffu,before.ratio,off));
    }
#endif
    if(before.sine>=angle || before.worst_angle<0)return false;
    Point p[4];incident(p,s.entries[s.begin[i]+before.worst_angle/6],m);
    Point base=dlogsin(p,before.worst_angle%6);
    double size=(len2(p[0],p[1])+len2(p[0],p[2])+len2(p[0],p[3]))/3;
    // The worst-angle gradient can point straight into the guard of
    // another cell. For a small sine try the shape and height gradients,
    // the regular-height target, and the component tangent to shape.
    bool severe=before.sine<.03;
    if(!severe)floor=larger(floor,.035);
    for(int direction=0;direction<(severe?5:1);++direction){
        Point gradient=base;
        if(direction){
            Point u=sub(p[1],p[0]),w=sub(p[2],p[0]),z=sub(p[3],p[0]);
            Point center=mul(plus(u,plus(w,z)),1./3.);
            Point normal=cross(sub(w,u),sub(z,u));
            Point height=mul(normal,1./dot(normal,sub(p[0],p[1])));
            double edges=len2(p[1],p[2])+len2(p[1],p[3])+len2(p[2],p[3]);
            Point mean=plus(mul(center,3./(edges+3*size)),mul(height,1./3.));
            if(direction==1)gradient=mean;
            else if(direction==2)gradient=height;
            else if(direction==3)gradient=plus(center,mul(normal,-::sqrt((2./9.)*edges/dot(normal,normal))));
            else if(dot(mean,mean)>0)gradient=plus(base,mul(mean,-dot(base,mean)/dot(mean,mean)));
            else continue;
        }
        double n=dot(gradient,gradient);
        if(!(n>0))continue;
        Point delta=mul(gradient,.24*::sqrt(size/n));
        double min_guard=smaller(before.guard,floor*floor);
        for(int trial=0;trial<8;++trial){
            Point dest=plus(v.p,delta);
            delta=mul(delta,.5);
            Shape after{before.sine,before.ratio*(severe?.85:1.),min_guard,-1};
            bool ok=true;
            for(int k=s.begin[i]+lane();k<s.begin[i+1];k+=width) {
                Point q[4];incident(q,s.entries[k],m);q[0]=dest;
                double d=det(q);
                if(!(d>0)){ok=false;break;}
                if(!after.update<true>(q,d,0)){ok=false;break;}
            }
            if(unanimous(ok) && move_to(m,i,dest,field,hint))return true;
        }
    }
    return false;
}

struct Score {
    double worst=1, guard=1;
    template<bool trial=false>
    LM_MOVE bool update(const Point* p,double d) {
        double lmax=0,sum=0;
        for (int j=1;j<4;++j) for (int k=0;k<j;++k) {
            double l=len2(p[j],p[k]);
            lmax=larger(lmax,l);
            sum+=l;
        }
        // Cube of the mean ratio and squared normalized determinant.
        if constexpr(trial)
            return !below(432*d*d,sum*sum*sum,worst) && !below(d*d,lmax*lmax*lmax,guard);
        worst=smaller(worst,432*d*d/(sum*sum*sum));
        guard=smaller(guard,d*d/(lmax*lmax*lmax));
        return true;
    }
};
struct Contribution {
    Point d;
    double k;
    LM_MOVE void merge(Contribution t){
        d=plus(d,t.d);k+=t.k;
    }
    LM_MOVE void add(Point& delta,double& sum,int j)const{
        delta=plus(delta,{take(d.x,j),take(d.y,j),take(d.z,j)});
        sum+=take(k,j);
    }
};
LM_MOVE Contribution force(Vertex v,Vertex u,double weight,bool shape){
    Point d=sub(u.p,v.p);
    double h=.5*(v.h+u.h),length=::sqrt(dot(d,d));
    double deviation=length-h;
    double k=shape?weight:weight*(h*h)/(h*h+16*deviation*deviation);
    double ratio=h/length;
    return {mul(d,k*(1-(shape?.65:.99)*ratio)),k};
}
template<bool shape>
LM_MOVE bool relax(MoveMesh m,MoveStars s,int i,const Lookup& field,double minimum,int& hint){
    const Vertex start=m.vertices[i];
    Point delta{};
    double total=0;
    Score base;
    const int begin=s.begin[i],end=s.begin[i+1];
#ifdef __CUDA_ARCH__
    // Groups of four lanes each process one component after transposing
    // their rows. This preserves the CPU order with one quarter of the
    // arithmetic and shuffles. The kernel uses 128 threads per block.
    __shared__ double scratch[128*4];
    double partial=0.;
    Point first0{},first1{},first2{},first3{};
    int first_corner=0;
#else
    Contribution group{};
#endif
    for(int q=begin;q<end;q+=width){
        Contribution row{};
        if(q+lane()<end){
            int id=s.entries[q+lane()],j=id%4;
            const auto& t=m.cells[id/4];
            Point p[4]={m.vertices[t.v[0]].p,m.vertices[t.v[1]].p,m.vertices[t.v[2]].p,m.vertices[t.v[3]].p};
#ifdef __CUDA_ARCH__
            // For the common case, keep one incident cell per lane alive
            // across the three trial locations. Higher valence is legal.
            if(q==begin){
                first0=p[0];first1=p[1];first2=p[2];first3=p[3];first_corner=j;
            }
#endif
            double d=det(p);
            base.update(p,d);
            double weight=::sqrt(d);
            row=force(start,m.vertices[t.v[j>0?0:1]],weight,shape);
            row.merge(force(start,m.vertices[t.v[j>1?1:2]],weight,shape));
            row.merge(force(start,m.vertices[t.v[j>2?2:3]],weight,shape));
        }
        // Sum four consecutive cell contributions in a fixed order.
        // A GPU warp broadcasts eight sums rather than 96 edge terms.
#ifdef __CUDA_ARCH__
        int row_start=4*threadIdx.x;
        scratch[row_start]=row.d.x;
        scratch[row_start+1]=row.d.y;
        scratch[row_start+2]=row.d.z;
        scratch[row_start+3]=row.k;
        __syncwarp();
        int component=lane()&3;
        int offset=(row_start&~15)+component;
        double group=scratch[offset]+scratch[offset+4]+scratch[offset+8]+scratch[offset+12];
        __syncwarp();
        int count=end-q<width?end-q:width;
        for(int src=0;src<count;src+=4)partial+=take(group,src+component);
#else
        group.merge(row);
        if(((q-begin)&3)==3 || q+1==end){
            group.add(delta,total,0);
            group={};
        }
#endif
    }
#ifdef __CUDA_ARCH__
    delta={take(partial,0),take(partial,1),take(partial,2)};
    total=take(partial,3);
    for(int off=16;off;off/=2){
        base.worst=smaller(base.worst,__shfl_xor_sync(0xffffffffu,base.worst,off));
        base.guard=smaller(base.guard,__shfl_xor_sync(0xffffffffu,base.guard,off));
    }
#endif
    delta=mul(delta,(shape?1.5:2.)/total);
    double floor=smaller(base.guard,minimum*minimum);
    if(!shape)base.worst=smaller(base.worst,.61*.61*.61);
    for(int step=0;step<3;++step){
        Point target=plus(start.p,delta);
        delta=mul(delta,.5);
        bool accept=true;
        for(int q=begin+lane();q<end;q+=width){
            Point p[4];
#ifdef __CUDA_ARCH__
            if(q==begin+lane()){
                p[0]=first_corner==0?target:first0;p[1]=first_corner==1?target:first1;
                p[2]=first_corner==2?target:first2;p[3]=first_corner==3?target:first3;
            }else
#endif
            {
                int link=s.entries[q],j=link%4;
                const auto& t=m.cells[link/4];
                for(int k=0;k<4;++k)p[k]=j==k?target:m.vertices[t.v[k]].p;
            }
            double d=det(p);
            if(!(d>0)){accept=false;break;}
            Score next{base.worst,floor};
            if(!next.update<true>(p,d)){accept=false;break;}
        }
        if(unanimous(accept) && move_to(m,i,target,field,hint))return true;
    }
    return false;
}
LM_MOVE bool place(MoveMesh m,MoveStars s,int i,Lookup field,int& hint,
                   const Options& opt,int sweep){
    if(sweep==opt.sweeps)return polish(m,s,i,field,hint,opt.quality,.27*.27);
    double floor=larger(.035,opt.quality);
    return sweep==0 ? relax<true>(m,s,i,field,floor,hint) : relax<false>(m,s,i,field,floor,hint);
}
#undef LM_MOVE
int cuda_place(Mesh&,const int* begin,const int* entries,const Grid&,
               const std::vector<Coeff>&,std::vector<int>& hints,
               const std::vector<std::vector<int>>&,Options);
}
