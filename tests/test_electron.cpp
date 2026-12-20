// One-step Biermann battery and manufactured electron compression.
// Usage: test_electron [N] [csv prefix]. No persistent files unless prefix supplied.
#include <mpi.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <string>
#include "physics/ElectronPressure.h"
#include "physics/Ambipolar.h"
#include "induction/EdgeEMF.h"
#include "induction/Faraday.h"
#include "uns/generate/HexMesh.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"

using namespace uns;
using namespace mhd;

int main(int argc,char **argv)
{
    MPI_Init(&argc,&argv);
    int rank,np;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&np);
    int failures=0;
    {
        const int N=argc>1 ? std::stoi(argv[1]) : 32;
        const double h=20./N, k=std::acos(-1.)/10, amp=.1*std::sin(k*h/2)/(k*h/2);
        // One wrapped layer suffices for the node/edge averages of this single RHS.
        // z-invariant data: use internal z faces; no boundary EMF overrides.
        BoxSpec box;
        box.nx=box.ny=N+2; box.nz=8;
        box.lo={-10-h,-10-h,0}; box.hi={10+h,10+h,1};
        const auto mesh=build_mesh(make_box(box));
        PartOptions po; po.method=PartMethod::Rcb;
        auto graph=build_cell_graph(mesh,compute_geometry(mesh),CostModel());
        const LocalMesh lm=Distributor(mesh,partition_cells(graph,np,po),np).build(rank);
        const auto &cx=lm.mesh.cx;
        const auto geo=compute_geometry(lm.mesh);
        comm::Exchanger ex(MPI_COMM_WORLD,lm);
        Config cfg;
        cfg.electron_pressure=cfg.ambipolar=true;
        cfg.sc=Scales::simple(5./3,1.,23.);
        cfg.sc.ne_floor=0.; cfg.sc.pressure_coef=1.;
        mercury::AmbipolarEMF battery(lm,geo);
        EdgeEMF assembly(lm,geo,ex);
        auto active=active_faces(cx);
        const auto nc=cx.n_cells();
        std::vector<double> H(5*nc),Na(5*nc),p(nc),E(cx.n_edges());
        for (int parallel=0; parallel<2; ++parallel) {
            for (Id c=0;c<cx.ent[3].n_owned;++c) {
                Vec3 x=geo.cell_center[c];
                auto wave=[&](double a){return 1.+amp*std::cos(k*std::remainder(a,20.));};
                const double n=wave(x.x);
                H[5*c]=.95*n; Na[5*c]=23*.05*n;
                p[c]=parallel?n:wave(x.y);
                H[5*c+4]=.95*p[c]; Na[5*c+4]=.05*p[c];
            }
            ex.forward(Dim::Cell,H.data(),5); ex.forward(Dim::Cell,Na.data(),5);
            ex.forward(Dim::Cell,p.data(),1);
            assembly.begin(E.data());
            battery.add(cfg,H.data(),Na.data(),E.data(),p.data());
            assembly.finish(E.data());
            std::vector<double> phi(cx.n_faces()), half(cx.n_faces()), rhs(cx.n_faces());
            faraday_update(cx,active,E.data(),rhs.data(),1.);
            faraday_update(cx,active,E.data(),phi.data(),.05);
            faraday_update(cx,active,E.data(),half.data(),.025);
            std::vector<double> values(N*N),layers(N*N*7);
            double mx[7]={};
            for (Id c=0;c<cx.ent[3].n_owned;++c) {
                double net=0;
                for (auto i=cx.c2f.begin(c);i<cx.c2f.end(c);++i) net+=cx.c2f.sgn[i]*phi[cx.c2f.idx[i]];
                mx[0]=std::max(mx[0],std::abs(net));
                mx[1]=std::max(mx[1],std::abs(net)/geo.cell_volume[c]);
            }
            for (Id e=0;e<cx.ent[1].n_owned;++e) {
                const Vec3 x=geo.edge_mid[e];
                if (std::abs(x.x)<=10 && std::abs(x.y)<=10) mx[2]=std::max(mx[2],std::abs(E[e]));
            }
            for (Id f=0;f<cx.ent[2].n_owned;++f) {
                const Vec3 a=geo.face_area[f], x=geo.face_center[f];
                if (std::abs(x.x)>10 || std::abs(x.y)>10) continue;
                if (std::abs(a.z)<1e-14) {
                    auto &v=mx[std::abs(a.x)>1e-14 ? 3 : 4];
                    v=std::max(v,std::abs(rhs[f])/geo.face_area_mag[f]); continue;
                }
                int l=int(std::lround(8*x.z));
                if (l<1 || l>7) continue;
                const int i=int((10+x.x)/h), j=int((10+x.y)/h);
                const double v=rhs[f]/a.z;
                layers[(l-1)*N*N+j*N+i]=v;
                if (l!=4) continue;
                values[j*N+i]=v;
                mx[5]=std::max(mx[5],std::abs(phi[f]/(.05*a.z)-half[f]/(.025*a.z)));
                mx[6]=std::max(mx[6],std::abs(v-phi[f]/(.05*a.z)));
                if (N==64 && i==48 && j==48 && !parallel) {
                    double edges[4]={};
                    for (auto b=cx.f2e.begin(f);b<cx.f2e.end(f);++b) {
                        Id e=cx.f2e.idx[b]; auto mid=geo.edge_mid[e], v0=geo.edge_vec[e];
                        bool hor=std::abs(v0.x)>1e-10;
                        int side=hor ? (mid.y<x.y?0:2) : (mid.x>x.x?1:3);
                        edges[side]=E[e]*((hor?v0.x:v0.y)>0?1.:-1.);
                    }
                    std::printf("BRTL %.16g %.16g %.16g %.16g flux_rate %.16g\n",edges[0],edges[1],edges[2],edges[3],v*h*h);
                }
            }
            MPI_Allreduce(MPI_IN_PLACE,mx,7,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
            for (auto *a:{&values,&layers})
                MPI_Allreduce(MPI_IN_PLACE,a->data(),int(a->size()),MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
            const char *label=parallel?"parallel":"cross";
            std::ofstream file;
            if (!rank && argc>2) {
                file.open(std::string(argv[2])+label+"_N"+std::to_string(N)+".csv");
                file<<"i,j,x,y,num,exact,error\n"<<std::setprecision(17);
            }
            double sum=0,maxerr=0,l1=0,ref=0,peak=0,zerr=0,refmax=0;
            auto w=[&](int i){return 1.+.1*std::cos(k*(-10.+i*h));};
            for (int j=0;j<N;++j) for (int i=0;i<N;++i) {
                const int idx=j*N+i;
                double y=values[idx],exact=parallel?0.:(1./w(i+1)-1./w(i))*(w(j+1)-w(j))/(h*h);
                if (!std::isfinite(y)) ++failures;
                for(int l=0;l<7;++l) zerr=std::max(zerr,std::abs(layers[l*N*N+idx]-y));
                sum+=h*h*y;maxerr=std::max(maxerr,std::abs(y-exact));l1+=std::abs(y-exact);
                ref+=std::abs(exact);refmax=std::max(refmax,std::abs(exact));peak=std::max(peak,std::abs(y));
                if(file.is_open())file<<i<<','<<j<<','<<-10+(i+.5)*h<<','<<-10+(j+.5)*h<<','<<y<<','<<exact<<','<<y-exact<<'\n';
            }
            if (!rank) std::printf("%s N=%d peak=%.12g L1=%.12g Linf=%.12g net=%.5g div=%.5g emf=%.8g xy=%.5g,%.5g half=%.5g rhs=%.5g plane=%.5g layers=%.5g\n",
                label,N,peak,l1/(parallel?N*N:ref),maxerr/(parallel?1.:refmax),mx[0],mx[1],mx[2],mx[3],mx[4],mx[5],mx[6],sum,zerr);
            if (maxerr>(parallel?1e-11:0.02/(N*N)) || mx[1]>1e-10 || mx[2]<1e-7 || mx[5]>1e-12 ||
                mx[6]>1e-12 || zerr>1e-10 || std::abs(sum)>1e-10 || mx[3]>1e-10 || mx[4]>1e-10) ++failures;
        }
        // Uniform pressure, u+ = 0, Hall drift ue = -0.1 x e_x:
        // after Euler on q, p_new = (1+0.1 dt)^gamma in each interior cell.
        cfg.hall=true; cfg.sc.hall_coef=1.; cfg.hall_r_min=cfg.hall_r_max=0.;
        auto bc=BoundaryInfo::build(lm,geo,cfg);
        ElectronTransport tr;
        std::vector<double> J(3*nc);
        for(Id c=0;c<nc;++c){p[c]=1.;J[3*c]=.1*geo.cell_center[c].x;}
        tr.prepare(cx,geo,bc,ex,cfg,p,J.data(),[](Id){return Vec3();},[](Id){return 1.;},[](Id){return 1.;});
        tr.advance(cx,cfg,p,.001);
        double err=0;
        for(Id c=0;c<cx.ent[3].n_owned;++c){
            auto x=geo.cell_center[c];
            if(std::abs(x.x)<10 && std::abs(x.y)<10 && x.z>.125 && x.z<.875)
                err=std::max(err,std::abs(p[c]-std::pow(1.0001,cfg.sc.gamma)));
        }
        MPI_Allreduce(MPI_IN_PLACE,&err,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
        if(!rank)std::printf("compression %.8g\n",err);
        if(err>1e-12) ++failures;
    }
    MPI_Finalize();
    return failures?1:0;
}
