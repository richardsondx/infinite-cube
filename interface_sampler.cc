// Binary stream of parent faces and two replica differences per updated box.
#include "fast_su2.cc"
#include <cstdio>
#include <cstdlib>

int main(int argc,char **argv){
    if(argc!=8) return 2;
    int n=atoi(argv[1]), b=n/2, count=atoi(argv[4]), burn=atoi(argv[5]), depth=atoi(argv[6]);
    double beta=atof(argv[2]);
    if(n<4 || n>32 || n%2 || count<1 || burn<0 || depth<2 || !(beta>=0 && beta<=100)) return 2;
    int dims[]={n,n,n,n}, plane=n*n*n;
    Lattice l(dims,beta,beta,strtoull(argv[3],nullptr,10),atoi(argv[7])!=0);
    std::vector<int> boxes[16];
    for(int j=0;j<l.vol;j++){
        int k=0;
        for(int x=j,d=0;d<4;d++,x/=n) k=2*k+(x%n)/b;
        boxes[k].push_back(j);
    }
    using Field=std::vector<float>;
    auto faces=[&](Field &out){
        for(int s=0;s<plane;s++){
            int x=(b-1)*plane+s;
            for(int d=1;d<4;d++){
                Q a=mul(l.links[x][0],l.links[l.up[x][0]][d]);
                Q c=mul(adj(l.links[l.up[x][d]][0]),adj(l.links[x][d]));
                out[3*s+d-1]=trace_product(a,c);
            }
        }
    };
    auto emit=[](const Field &v){
        if(fwrite(v.data(),sizeof(float),v.size(),stdout)!=v.size()) std::exit(3);
    };
    for(int i=0;i<burn;i++) l.sweep();
    Field tmp(3*plane), first[2]={tmp,tmp};
    for(int i=0;i<count;i++){
        l.sweep(); l.sweep();
        faces(tmp); emit(tmp);
        auto parent=l.links;
        for(auto &box:boxes){
            for(int stream=0;stream<2;stream++){
                for(int x:box) l.links[x]=parent[x];
                for(int t=1;t<=depth;t++){
                    for(int m=0;m<4;m++) for(int x:box){
                        auto s=l.staple(x,m);
                        double h=std::sqrt(norm2(s));
                        Q q=l.tilt_sample(h);
                        if(h>0){
                            Q a=adj(s);
                            for(double &v:a) v/=h;
                            q=mul(q,a);
                        }
                        l.links[x][m]=q;
                    }
                    if(t==1 || t==depth){
                        auto &v=first[t==depth];
                        if(!stream) faces(v);
                        else{
                            faces(tmp);
                            for(size_t j=0;j<v.size();j++) tmp[j]=v[j]-tmp[j];
                            emit(tmp);
                        }
                    }
                }
            }
            for(int x:box) l.links[x]=parent[x];
        }
    }
    return fflush(stdout)!=0;
}
