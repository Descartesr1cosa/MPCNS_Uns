// Lunar branch verification (MPI, any number of ranks):
//  A  conductivity profile: table values, log-space interpolation up to 0.85 R, linear 0.85 -> 0.97 R, constant below 0.02 R, cap of eta
//  B  solid ball mesh (cubed sphere + core cube): valid complex, positive volumes, no inner boundary, solid volume = 4/3 pi to discretisation error
//  C  free stream far from the Moon (Hall + ambipolar on, every face inflow): the uniform solar wind and B are preserved
//  D  resistive decay in a solid cube:  B_x = sin(k y) sin(k z)  decays like exp(-2 eta k^2 t)   (per-edge resistivity of ImplicitInduction).
//     The edge form has the natural condition 'tangential B = 0' on the boundary of the solid; this mode satisfies it (in the Moon the
//     solid is enclosed by fluid cells, so no such boundary exists - one reason for the core cube instead of an inner hole).
//  E  short Moon run on the ball mesh: div B at round-off, rho > 0, mass lost through the absorbing dayside surface
#include <mpi.h>

#include <cmath>
#include <cstdio>

#include "TestUtil.h"
#include "diagnostics/DivB.h"
#include "driver/LunarSolver.h"
#include "induction/Faraday.h"
#include "uns/complex/Validate.h"
#include "uns/generate/HexMesh.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"

using namespace uns;
using namespace mhd;
using namespace lunar;

namespace
{
LocalMesh local_of(const Mesh &m, int nranks, int rank)
{
    Geometry g = compute_geometry(m);
    CellGraph cg = build_cell_graph(m, g, CostModel());
    PartOptions po;
    po.method = PartMethod::Rcb;
    Distributor d(m, partition_cells(cg, nranks, po), nranks);
    return d.build(rank);
}

Params base_params()
{
    Params p;
    for (const char *a : {"write_vtk=0", "write_fields=0", "log_every=0", "is_Hall_Efield=1", "is_Ambipolar_Efield=1", "r_min=1.1", "r_max=1.2",
                          "sw_n_cc=5", "sw_T_K=1.5e5", "sw_u_kms=-400,0,0", "sw_B_nT=0,0,2", "CFL=0.5", "second_order=0",
                          "lunar_sigma_r=0.02,0.10,0.20,0.30,0.40,0.50,0.60,0.70,0.80,0.85,0.97",
                          "lunar_sigma_S_m=5.12869e-01,3.27821e-01,1.81145e-01,8.46475e-02,3.05182e-02,1.15148e-02,4.27800e-03,1.12251e-03,7.95163e-05,7.95775e-08,0",
                          "lunar_sigma_log_r_max=0.85", "lunar_eta_cap=1000"})
        p.set_override(a);
    return p;
}

Mesh ball_mesh(int ncube, int nsolid, int nr, double r_in, double r_out)
{
    CubedSphereSpec s;
    s.ncube = ncube; s.nr = nr; s.n_solid = nsolid;
    s.r_in = r_in; s.r_surf = 1.0; s.r_out = r_out; s.r_stretch = 1.1;
    s.core_cube = true;
    return build_mesh(make_cubed_sphere_shell(s));
}

// ------------------------------------------------------------------------------------------------ A
void test_profile(int rank)
{
    const LunarParams lp = LunarParams::from_params(base_params());
    const ConductivityProfile &c = lp.sigma;
    const double s05 = c.sigma_at(0.5), s055 = c.sigma_at(0.55), s091 = c.sigma_at(0.91);
    const double geo = std::sqrt(1.15148e-02 * 4.27800e-03), lin = 7.95775e-08 * 0.5;
    if (rank == 0)
        std::printf("[A profile] sigma(0)=%.5e sigma(0.5)=%.5e sigma(0.55)=%.5e (geometric mean %.5e) sigma(0.91)=%.4e (linear %.4e) sigma(0.99)=%g eta(0.99)=%g eta(0.02)=%.3e floor %.3e S/m\n",
                    c.sigma_at(0.0), s05, s055, geo, s091, lin, c.sigma_at(0.99), c.eta_nd(0.99), c.eta_nd(0.02), c.sigma_floor());
    CHECK(std::abs(c.sigma_at(0.0) - 5.12869e-01) < 1e-12);
    CHECK(std::abs(s05 - 1.15148e-02) < 1e-12);
    CHECK(std::abs(s055 / geo - 1.0) < 1e-12);
    CHECK(std::abs(s091 / lin - 1.0) < 1e-9);
    CHECK(c.sigma_at(0.99) == 0.0 && c.eta_nd(0.99) == c.eta_cap);
    CHECK(std::abs(c.eta_nd(0.02) * c.mu0_UL * 5.12869e-01 - 1.0) < 1e-12);
}

// ------------------------------------------------------------------------------------------------ B
void test_ball(int rank)
{
    const Mesh m = ball_mesh(6, 4, 10, 0.4, 3.0);
    const TopologyReport t = validate_topology(m.cx);
    const Geometry g = compute_geometry(m);
    const GeometryReport gr = check_geometry(m, g);
    double vs = 0;
    long nin = 0, nsolid = 0;
    for (Id c = 0; c < m.cx.n_cells(); ++c)
        if (m.cx.cell_material[c] == kSolid) { vs += g.cell_volume[c]; ++nsolid; }
    for (Id f = 0; f < m.cx.n_faces(); ++f) nin += m.cx.f2c.count(f) == 1 && norm(g.face_center[f]) < 1.5; // a hole would show up here
    const double vex = 4.0 / 3.0 * 3.14159265358979 * 1.0;
    if (rank == 0) std::printf("[B ball] %s | %s | solid cells %ld, solid volume %.5f (sphere %.5f, rel %.2e), boundary faces inside r<1.5: %ld\n", t.summary().c_str(),
                               gr.summary().c_str(), nsolid, vs, vex, vs / vex - 1.0, nin);
    CHECK(t.ok);
    CHECK(gr.ok);
    CHECK(nin == 0);
    CHECK(std::abs(vs / vex - 1.0) < 0.05); // flat panel facets of a 6-cell-per-edge sphere: -3 %
}

// ------------------------------------------------------------------------------------------------ C
void test_freestream(MPI_Comm comm, int rank, int np)
{
    BoxSpec bs;
    bs.nx = bs.ny = bs.nz = 4;
    bs.lo = {20, 3, -1}; bs.hi = {22, 5, 1};
    LocalMesh lm = local_of(build_mesh(make_box(bs)), np, rank);
    Params p = base_params();
    p.set_override("bc_default=inflow");
    LunarSolver s(comm, lm, LunarParams::from_params(p));
    s.initialize();
    const std::vector<double> U0 = s.U(), P0 = s.phi();
    for (int i = 0; i < 6; ++i) s.step(1e9);
    double loc[2] = {0, 0}, g[2];
    for (Id c = 0; c < lm.mesh.cx.ent[3].n_owned; ++c)
        for (int m = 0; m < 5; ++m) loc[0] = std::max(loc[0], std::abs(s.U()[5 * c + m] - U0[5 * c + m]));
    for (Id f = 0; f < lm.mesh.cx.ent[2].n_owned; ++f) loc[1] = std::max(loc[1], std::abs(s.phi()[f] - P0[f]));
    MPI_Allreduce(loc, g, 2, MPI_DOUBLE, MPI_MAX, comm);
    if (rank == 0) std::printf("[C freestream, np=%d] max change after 6 steps: U %.2e, induced flux %.2e\n", np, g[0], g[1]);
    CHECK(g[0] < 1e-12);
    CHECK(g[1] < 1e-12);
}

// ------------------------------------------------------------------------------------------------ D
void test_resistive_decay(MPI_Comm comm, int rank, int np)
{
    BoxSpec bs;
    bs.nx = 2; bs.ny = bs.nz = 12;
    bs.lo = {0, 0, 0}; bs.hi = {0.25, 1, 1};
    HexMesh h = make_box(bs);
    for (int &m : h.material) m = kSolid;
    LocalMesh lm = local_of(build_mesh(h), np, rank);
    const CellComplex &cx = lm.mesh.cx;
    const Geometry geo = compute_geometry(lm.mesh);
    comm::Exchanger ex(comm, lm);
    Config cfg;
    cfg.ind_rtol = 1e-10; cfg.ind_max_it = 400;
    ImplicitInduction ind(lm, geo, ex, cfg);
    const double eta = 0.01, k = 3.14159265358979, dt = 0.02, T = 2.0;
    ind.set_edge_resistivity(std::vector<double>(cx.n_edges(), eta));
    std::vector<double> A(cx.n_edges()), Phi(cx.n_faces(), 0.0);
    for (Id e = 0; e < cx.n_edges(); ++e) // A_z = -cos(k y) sin(k z) / k  ->  B_x = sin(k y) sin(k z)
        A[e] = dot(Vec3(0, 0, -std::cos(k * geo.edge_mid[e].y) * std::sin(k * geo.edge_mid[e].z) / k), geo.edge_vec[e]);
    for (Id f = 0; f < cx.n_faces(); ++f)
        for (auto q = cx.f2e.begin(f); q < cx.f2e.end(f); ++q) Phi[f] += cx.f2e.sgn[q] * A[cx.f2e.idx[q]];
    const std::vector<double> P0 = Phi;
    const auto active = active_faces(cx);
    std::vector<char> dir(cx.n_edges(), 0);
    std::vector<double> E0(cx.n_edges(), 0.0), E(cx.n_edges());
    const int n = static_cast<int>(std::lround(T / dt));
    double worst = 0;
    for (int i = 0; i < n; ++i)
    {
        double res = 0;
        ind.solve(Phi.data(), E0.data(), dir, dt, E.data(), &res);
        faraday_update(cx, active, E.data(), Phi.data(), dt);
        ex.forward(Dim::Face, Phi.data(), 1);
        worst = std::max(worst, div_b(cx, Phi.data()).max_rel);
    }
    double loc[3] = {0, 0, worst}, g[3];
    for (Id f = 0; f < cx.ent[2].n_owned; ++f) { loc[0] += Phi[f] * P0[f]; loc[1] += P0[f] * P0[f]; }
    MPI_Allreduce(loc, g, 2, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(loc + 2, g + 2, 1, MPI_DOUBLE, MPI_MAX, comm);
    const double amp = g[0] / g[1], exact = std::exp(-2.0 * eta * k * k * T);
    if (rank == 0) std::printf("[D resistive decay, np=%d] amplitude %.6f, exact exp(-2 eta k^2 t) %.6f (rel %.2e), max div B %.2e\n", np, amp, exact, amp / exact - 1.0, g[2]);
    CHECK(std::abs(amp / exact - 1.0) < 1e-2);
    CHECK(g[2] < 1e-12);
}

// ------------------------------------------------------------------------------------------------ E
void test_moon(MPI_Comm comm, int rank, int np)
{
    LocalMesh lm = local_of(ball_mesh(4, 3, 9, 0.4, 3.0), np, rank);
    LunarSolver s(comm, lm, LunarParams::from_params(base_params()));
    s.initialize();
    const LunarSolver::Diag d0 = s.diagnostics();
    for (int i = 0; i < 40; ++i) s.step(1e9);
    const LunarSolver::Diag d = s.diagnostics();
    if (rank == 0)
        std::printf("[E Moon, np=%d] t=%.4f after 40 steps: div B %.2e, rho [%.4e, %.4e], |u|max %.4f, mass %.10e -> %.10e, gmres %.1f it/step\n", np, d.time, d.div_b,
                    d.rho_min, d.rho_max, d.u_max, d0.mass, d.mass, d.gmres_it);
    CHECK(d.div_b < 1e-12);
    CHECK(d.rho_min > 0 && std::isfinite(d.mass) && d.u_max < 3.0);
    CHECK(d.mass < d0.mass); // the dayside surface absorbs the solar wind
}
} // namespace

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rank, np;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &np);
    test_profile(rank);
    test_ball(rank);
    test_freestream(MPI_COMM_WORLD, rank, np);
    test_resistive_decay(MPI_COMM_WORLD, rank, np);
    test_moon(MPI_COMM_WORLD, rank, np);
    int fails = g_failures, all = 0;
    MPI_Allreduce(&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0) std::printf("%s\n", all ? "TEST FAILED" : "TEST PASSED");
    MPI_Finalize();
    return all ? 1 : 0;
}
