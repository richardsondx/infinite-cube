// Endpoint plane scores for two independent scans with the same frozen exterior.
#include "fast_su2.cc"
#include <cstdio>
#include <cstdlib>

int main(int argc,char** argv) {
    if(argc!=8) return 2;
    int n=atoi(argv[1]), w=atoi(argv[2]), count=atoi(argv[4]), burn=atoi(argv[5]);
    double beta=atof(argv[3]);
    if(n<4 || n>32 || n%2 || w<1 || n%w || count<1 || burn<0 || !(beta>=0 && beta<=100)) return 2;
    int shape[]={n,n,n,n}, area=n*n*n;
    Lattice l(shape,beta,beta,strtoull(argv[6],nullptr,10),atoi(argv[7])!=0);
    auto plane=[&](int t){
        double sum=0;
        for(int x=t*area;x<(t+1)*area;x++){
            Q a=mul(l.links[x][0],l.links[l.up[x][0]][1]);
            Q b=mul(adj(l.links[l.up[x][1]][0]),adj(l.links[x][1]));
            sum+=1-trace_product(a,b);
        }
        return sum/std::sqrt(area);
    };
    for(int i=0;i<burn;i++) l.sweep();
    for(int i=0;i<count;i++) {
        l.sweep(); l.sweep();
        const auto parent=l.links;
        for(int start=0;start<n;start+=w){
            int lo=start*area, hi=lo+w*area, t=start+(w-1)/2;
            printf("%.14g",plane(t));
            for(int r=0;r<2;r++){
                for(int depth=1;depth<=4;depth++){
                    for(int m=0;m<4;m++) for(int parity=0;parity<2;parity++)
                        for(int x=lo;x<hi;x++){
                            if((x%n+x/n%n+x/n/n%n+x/area)%2!=parity) continue;
                            auto s=l.staple(x,m);
                            double h=std::sqrt(norm2(s));
                            auto q=l.tilt_sample(h);
                            if(h>0){
                                auto a=adj(s);
                                for(double &v:a) v/=h;
                                q=mul(q,a);
                            }
                            l.links[x][m]=q;
                        }
                    if(depth!=3) printf(" %.14g",plane(t));
                }
                std::copy(parent.begin()+lo,parent.begin()+hi,l.links.begin()+lo);
            }
            puts("");
        }
    }
}
