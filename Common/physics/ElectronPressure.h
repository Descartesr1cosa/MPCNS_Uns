#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "boundary/BoundaryInfo.h"
#include "induction/ImplicitInduction.h"
#include "uns/comm/Exchanger.h"
#include "uns/io/MeshIO.h"

namespace mhd {
// For adiabatic electrons q=p_e^(1/gamma) obeys a continuity equation.
// Transport q with a common oriented face velocity. Apply physical sources
// to pressure separately. All persistent pressure arrays use local cell ids.
struct ElectronTransport {
    std::vector<uns::Vec3> velocity;
    std::vector<double> q, rate, limit;
    double dt_min = 1e300;

    template<class Closure>
    static void initialize(const uns::CellComplex &cx, const Config &cfg,
                           std::vector<double> &p, Closure closure, ImplicitInduction *ind=nullptr)
    {
        if (!cfg.electron_pressure) return;
        p.resize(cx.n_cells());
        for (uns::Id c=0; c<cx.n_cells(); ++c)
            p[c] = cx.cell_material[c]==uns::kFluid ? std::max(cfg.p_floor,closure(c)) : 0.;
        if (cfg.init_fields.empty()) return;
        for (const auto &fr : uns::io::read_fields(cfg.init_fields)) {
            if (ind && fr.name=="_emf_guess" && fr.dim==uns::Dim::Edge && fr.ncomp==1) {
                std::vector<double> guess(cx.n_edges());
                for (uns::Id e=0; e<cx.n_edges(); ++e) {
                    guess[e]=fr.values.at(cx.ent[1].gid[e]);
                    if (!std::isfinite(guess[e])) throw std::runtime_error("Invalid EMF restart");
                }
                ind->restore_correction(std::move(guess));
            }
            if (fr.name!="p_e") continue;
            if (fr.dim!=uns::Dim::Cell || fr.ncomp!=1) throw std::runtime_error("Invalid p_e field");
            for (uns::Id c=0; c<cx.n_cells(); ++c) {
                if (cx.cell_material[c]!=uns::kFluid) continue;
                const double x=fr.values.at(cx.ent[3].gid[c]);
                if (!std::isfinite(x) || x<0) throw std::runtime_error("Invalid restart p_e");
                p[c]=std::max(x,cfg.p_floor);
            }
        }
    }

    template<class IonVelocity, class Density, class Inflow>
    void prepare(const uns::CellComplex &cx, const uns::Geometry &geo, const BoundaryInfo &bc,
                 uns::comm::Exchanger &ex, const Config &cfg, std::vector<double> &p,
                 const double *J, IonVelocity uplus, Density ne_eff, Inflow pin, bool absorb=false)
    {
        using namespace uns;
        ex.forward(Dim::Cell,p.data(),1);
        velocity.resize(cx.n_cells());
        q.resize(cx.n_cells());
        rate.resize(cx.n_cells());
        limit.resize(cx.n_cells());
        const double g=cfg.sc.gamma, width=cfg.hall_r_max-cfg.hall_r_min;
        const double mid=0.5*(cfg.hall_r_max+cfg.hall_r_min);
        for (Id c=0; c<cx.n_cells(); ++c) {
            if (cx.cell_material[c]!=kFluid) continue;
            q[c]=std::pow(p[c],1./g);
            if (c>=cx.ent[3].n_owned) continue;
            velocity[c]=uplus(c);
            if (cfg.hall && cfg.sc.hall_coef>0 && ne_eff(c)>0) {
                const double r=norm(geo.cell_center[c]);
                const double taper=width<=0 ? double(r>=cfg.hall_r_min) : 0.5*(1.+std::tanh(2.*(r-mid)/width));
                velocity[c]-=(taper*cfg.sc.hall_coef/ne_eff(c))*Vec3(J[3*c],J[3*c+1],J[3*c+2]);
            }
        }
        static_assert(sizeof(Vec3)==3*sizeof(double),"packed velocity");
        ex.forward(Dim::Cell,reinterpret_cast<double*>(velocity.data()),3);
        dt_min=1e300;
        for (Id c=0; c<cx.ent[3].n_owned; ++c) {
            if (cx.cell_material[c]!=kFluid) continue;
            double flux=0, den=0;
            const double ce=std::sqrt(g*p[c]/std::max(ne_eff(c),1e-30));
            for (auto k=cx.c2f.begin(c); k<cx.c2f.end(c); ++k) {
                const Id f=cx.c2f.idx[k];
                const Vec3 A=double(cx.c2f.sgn[k])*geo.face_area[f];
                double v=dot(velocity[c],A), other=q[c];
                if (bc.face_kind[f]==FaceKind::Interior) {
                    const auto b=cx.f2c.begin(f);
                    const Id o=cx.f2c.idx[b]==c ? cx.f2c.idx[b+1] : cx.f2c.idx[b];
                    v=0.5*dot(velocity[c]+velocity[o],A);
                    other=q[o];
                } else if (bc.face_kind[f]==FaceKind::Inflow) {
                    v=dot(cfg.u_inf,A);
                    other=std::pow(std::max(pin(f),cfg.p_floor),1./g);
                } else if (bc.face_kind[f]==FaceKind::Wall) {
                    v=absorb ? std::max(0.,v) : 0.;
                }
                flux+=v*(v>=0 ? q[c] : other);
                den+=std::abs(v)+ce*geo.face_area_mag[f];
            }
            rate[c]=-flux/geo.cell_volume[c];
            limit[c]=std::min(cfg.cfl,0.9)*geo.cell_volume[c]/std::max(den,1e-300);
            dt_min=std::min(dt_min,limit[c]);
        }
    }

    void advance(const uns::CellComplex &cx, const Config &cfg, std::vector<double> &p,
                 double dt, const double *local=nullptr, const double *photo=nullptr) const
    {
        for (uns::Id c=0; c<cx.ent[3].n_owned; ++c) {
            if (cx.cell_material[c]!=uns::kFluid) continue;
            const double h=local ? local[c] : dt;
            double x=std::pow(std::max(q[c]+h*rate[c],0.),cfg.sc.gamma);
            if (photo && cfg.chemistry) x+=h*(cfg.sc.gamma-1.)*cfg.sc.a6*photo[c]*cfg.chem.Tn0;
            if (!std::isfinite(x)) throw std::runtime_error("Nonfinite electron pressure");
            p[c]=std::max(x,cfg.p_floor);
        }
    }
};
} // namespace mhd
