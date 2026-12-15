// Parent + one conditionally independent redraw per parity for every 01 plane.
#include "fast_su2.cc"
#include <cstdio>
#include <cstdlib>

int main(int argc, char **argv) {
    if (argc != 7) return 2;
    int n=atoi(argv[1]), count=atoi(argv[3]), burn=atoi(argv[4]);
    double beta=atof(argv[2]);
    if(n<4 || n>32 || n%2 || !(beta>0 && beta<=100) || count<1 || burn<0) return 2;
    int dims[]={n,n,n,n}, area=n*n*n;
    Lattice l(dims,beta,beta,strtoull(argv[5],nullptr,10),atoi(argv[6])!=0);
    for(int i=0;i<burn;i++) l.sweep();
    std::vector<Q> refreshed(l.vol);
    std::vector<int> parity(l.vol);
    for(int x=0;x<l.vol;x++)
        parity[x]=(x%n+x/n%n+x/n/n%n+x/area)%2;
    for(int i=0;i<count;i++) {
        l.sweep(); l.sweep();
        // All staples use the unchanged parent. Never combine the two colors.
        for(int x=0;x<l.vol;x++) {
            auto s=l.staple(x,1);
            double h=std::sqrt(norm2(s));
            auto q=l.tilt_sample(h);
            if(h>0) {
                auto a=adj(s);
                for(double &v:a) v/=h;
                q=mul(q,a);
            }
            refreshed[x]=q;
        }
        for(int color=-1;color<2;color++) {
            auto link=[&](int x) -> const Q& {
                return parity[x]==color ? refreshed[x] : l.links[x][1];
            };
            for(int t=0;t<n;t++) {
                double total=0;
                for(int x=t*area;x<(t+1)*area;x++) {
                    Q a=mul(l.links[x][0],link(l.up[x][0]));
                    Q b=mul(adj(l.links[l.up[x][1]][0]),adj(link(x)));
                    total+=1-trace_product(a,b);
                }
                printf("%.15g ",beta*total/std::sqrt(area));
            }
        }
        puts("");
    }
}
