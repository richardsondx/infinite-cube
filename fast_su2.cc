#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>
using Q = std::array<double,4>;
using Neighbors = std::array<int,4>;
static inline Q adj(const Q &a){return {a[0],-a[1],-a[2],-a[3]};}
// Matrix convention a I + i(x sigma_x + y sigma_y + z sigma_z), matched to su2_heatbath.py.
static inline Q mul(const Q &a,const Q &b){
    return {a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],
      a[0]*b[1]+a[1]*b[0]-a[2]*b[3]+a[3]*b[2],
      a[0]*b[2]+a[2]*b[0]-a[3]*b[1]+a[1]*b[3],
      a[0]*b[3]+a[3]*b[0]-a[1]*b[2]+a[2]*b[1]};
}
static inline double norm2(const Q &a){return a[0]*a[0]+a[1]*a[1]+a[2]*a[2]+a[3]*a[3];}
static inline double trace_product(const Q &a,const Q &b){
    return a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
}
struct Lattice {
    std::array<int,4> shape;
    std::array<double,2> beta;
    int vol=1;
    std::mt19937_64 rng;
    std::normal_distribution<double> normal{0,1};
    std::gamma_distribution<double> gamma{1.5,1};
    std::uniform_real_distribution<double> uni{0,1};
    std::vector<std::array<Q,4>> links;
    std::vector<Neighbors> up,down;
    std::array<std::vector<int>,2> coloring;
    Lattice(const int *dims,double bt,double bs,uint64_t seed,bool hot)
        :shape{dims[0],dims[1],dims[2],dims[3]},beta{bs,bt},rng(seed) {
        for(int n:shape)vol*=n;
        links.resize(vol);
        up.resize(vol); down.resize(vol);
        std::array<int,4> stride{shape[1]*shape[2]*shape[3],shape[2]*shape[3],shape[3],1};
        for(int x=0;x<vol;++x){
            int p=0;
            for(int d=0;d<4;++d){
                int a=(x/stride[d])%shape[d];
                up[x][d]= x + (a+1==shape[d] ? 1-shape[d] : 1)*stride[d];
                down[x][d]= x + (a==0 ? shape[d]-1 : -1)*stride[d];
                p+=a;
                links[x][d] = hot ? haar() : Q{1,0,0,0};
            }
            coloring[p%2].push_back(x);
        }
    }
    Q haar(){
        Q q; double h;
        do { q={normal(rng),normal(rng),normal(rng),normal(rng)};h=norm2(q); } while(h==0);
        h=1/std::sqrt(h);
        for(double &x:q)x*=h;
        return q;
    }
    Q tilt_sample(double h) {
        if(h<1){
            Q q;
            do {q=haar();} while (h && uni(rng)>=std::exp(h*(q[0]-1)));
            return q;
        }
        double delta;
        do {delta=gamma(rng)/h;} while(delta>=2 || uni(rng)>=std::sqrt(1-delta/2));
        double x,y,z,d;
        do{x=normal(rng); y=normal(rng); z=normal(rng); d=x*x+y*y+z*z;}while(d==0);
        double r=std::sqrt(delta*(2-delta)/d);
        return {1-delta,r*x,r*y,r*z};
    }
    Q staple(int x,int m) const {
        Q s{0,0,0,0};
        for(int n=0;n<4;++n)if(n!=m){
            int p=up[x][m], q=up[x][n], b=down[x][n], c=up[b][m];
            Q f=mul(mul(links[p][n],adj(links[q][m])),adj(links[x][n]));
            Q g=mul(mul(adj(links[c][n]),adj(links[b][m])),links[b][n]);
            double k=beta[m==0 || n==0];
            for(int j=0;j<4;++j)s[j]+=k*(f[j]+g[j]);
        }
        return s;
    }
    void sweep(){
        for(int m=0;m<4;++m)for(const auto &color:coloring)for(int x:color){
            Q s=staple(x,m);
            double h=std::sqrt(norm2(s));
            Q q=tilt_sample(h);
            if(h>0){
                double m1=1/h;
                Q r{m1*s[0],-m1*s[1],-m1*s[2],-m1*s[3]};
                q=mul(q,r);
            }
            links[x][m]=q;
        }
    }
    double score() const {
        double s=0;
        for(int x=0;x<vol;++x)for(int m=0;m<4;++m)for(int n=m+1;n<4;++n){
            auto a=mul(links[x][m],links[up[x][m]][n]);
            auto b=mul(adj(links[up[x][n]][m]),adj(links[x][n]));
            s+=trace_product(a,b);
        }
        return s;
    }
    void modes(int w,double *out) const {
        int v=vol/shape[0];
        std::fill(out,out+3*shape[0],0.);
        std::vector<std::array<Q,3>> prod(vol);
        std::vector<std::array<int,3>> jump(vol);
        for(int x=0;x<vol;++x)for(int i=1;i<4;++i){
            int y=up[x][i]; Q q=links[x][i];
            for(int k=1;k<w;++k){q=mul(q,links[y][i]);y=up[y][i];}
            prod[x][i-1]=q; jump[x][i-1]=y;
        }
        for(int x=0;x<vol;++x){
            int j=0;
            for(int m=0;m<3;++m)for(int n=m+1;n<3;++n){
                auto a=mul(prod[x][m],prod[jump[x][m]][n]);
                auto b=mul(adj(prod[jump[x][n]][m]),adj(prod[x][n]));
                out[(x/v)*3+j++]+=trace_product(a,b);
            }
        }
        double f=1/std::sqrt(double(v));
        for(int x=0;x<3*shape[0];++x)out[x]*=f;
    }
};
extern "C" {
void *fs_new(const int *shape,double bt,double bs,uint64_t seed,int hot) {
    try{return new Lattice(shape,bt,bs,seed,hot);}catch(...){return nullptr;}
}
void fs_free(void *p){delete static_cast<Lattice*>(p);}
void fs_sweep(void *p,int n){auto &l=*static_cast<Lattice*>(p);for(int i=0;i<n;++i)l.sweep();}
double fs_score(void *p){return static_cast<Lattice*>(p)->score();}
int fs_modes(void *p,int w,double *out){
    try {static_cast<Lattice*>(p)->modes(w,out);return 1;} catch(...) {return 0;}
}
void fs_swap(void *a,void *b){static_cast<Lattice*>(a)->links.swap(static_cast<Lattice*>(b)->links);}
void fs_staple(void *p,int dir,double *q){
    auto &l=*static_cast<Lattice*>(p);
    for(int x=0;x<l.vol;++x)for(double t:l.staple(x,dir))*q++=t;
}
void fs_get(void *p,double *q){
    for(auto &row:static_cast<Lattice*>(p)->links)for(auto &a:row) for(double x:a)*q++=x;
}
void fs_set(void *p,const double *q){
    for(auto &row:static_cast<Lattice*>(p)->links)for(auto &a:row) for(double &x:a)x=*q++;
}
}
