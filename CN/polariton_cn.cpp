#include <complex>
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include <cstddef>
#include <algorithm>
using namespace std;

//Constants

using cd = complex<double>;
static constexpr double HBAR_meV_ps = 0.6582119569; //hbar in meV*ps
static const cd II(0.0, 1.0); //i (iota)
static constexpr double PI = 3.14159265358979323846;

static const string OUT_PREFIX = "";


// ---------------------------------------------------------------------------
//  Physical parameters for one regime.
//
//  Units: energies in meV, times in ps.  The total population is normalised
//  to N_T(0) = 1, so the coefficient multiplying |psi|^2 is numerically equal
//  to the paper's quoted U*N_T(0).
// ---------------------------------------------------------------------------
struct Params {
    string tag; // output file stem
    string label; //description
    double J; // tunnel coupling  [meV]
    double EL0; // bare left  site energy [meV]
    double ER0;  // bare right site energy [meV]
    double UN0; // U * N_T(0), the interaction strength  [meV]
    double tau_ps; // polariton lifetime [ps]
    double z0; // initial population imbalance
    double phi0; // initial phase difference [rad]
    double t_end; // integration span  [ps]
    double dt; // fixed time step [ps]
    int out_every;  // write one CSV row every this many steps
};



struct Psi{
    cd L, R;
};


struct Trajectory{
    vector<double> t_ps;
    vector<double> z;
    vector<double> phi; // UNWRAPPED/ running phase
    vector<double> Lambda_t; //U N_T(t) / (2J)
    vector<double> N_T;  // total population (diagnostic only)
    size_t total_inner_iters = 0;
    size_t n_steps= 0;
    int max_inner_iters = 0;
};


// ---------------------------------------------------------------------------
//  Initial condition:  (z0, phi0)  ->  (psi_L, psi_R)

//  Invert the Madelung transform with N_{L,R} = (N_T/2)(1 +- z) and the global
//  phase fixed (it is unobservable) by setting theta_R = 0:
//      psi_L = sqrt( (1 + z0)/2 ) * exp(i phi0)
//      psi_R = sqrt( (1 - z0)/2 )
// ---------------------------------------------------------------------------
static Psi initial_state(double z0, double phi0) {
    const double nL = 0.5 * (1.0 + z0);
    const double nR = 0.5 * (1.0 - z0);
    Psi p;
    p.L = sqrt(nL) * exp(II * phi0);
    p.R = sqrt(nR);
    return p;
}



static inline double population_imbalance(const Psi& p) {
    const double nL = norm(p.L);
    const double nR = norm(p.R);
    return (nL - nR) / (nL + nR);
}

static inline double total_population(const Psi& p) {
    return norm(p.L) + norm(p.R);
}

static inline double phase_difference(const Psi& p) {
    return arg(p.L*conj(p.R));
}

// Map x into (-pi, pi].
static inline double wrap_pi(double x) {
    return x - 2.0 * PI * floor((x + PI) / (2.0 * PI));
}


// ---------------------------------------------------------------------------
//  ONE CRANK-NICOLSON STEP.
//  Solves      A psi^{n+1} = b,        A = I + i*a*H[psi^{n+1}]
//              b = (I - i*a*H[psi^n]) psi^n,      a = dt / (2 hbar)
// ---------------------------------------------------------------------------
static Psi cn_step(const Psi& p,const Params& pr, double dt, int& iters_used, double inner_tol = 1e-12, int max_iters = 50){
    const double a =dt/(2.0 * HBAR_meV_ps);

    const cd decay =(pr.tau_ps>0.0) ? -II * HBAR_meV_ps/ (2.0 * pr.tau_ps) : cd(0.0, 0.0);
    const cd offd = II * a * pr.J;   // = i*a*(J),tunnelling

    const cd dL_n = pr.EL0 + pr.UN0 * norm(p.L) + decay;
    const cd dR_n = pr.ER0 + pr.UN0 * norm(p.R) + decay;

    //b = (I - i a H^n) psi^n
    const cd bL = (1.0 - II * a * dL_n) * p.L + offd * p.R;
    const cd bR = (1.0 - II * a * dR_n) * p.R + offd * p.L;

    Psi cur = p;
    Psi prev;

    int k = 0;
    for (; k < max_iters; ++k) {

        // Diagonal of H^{n+1} built from the current iterate's density.
        const cd dL = pr.EL0 + pr.UN0 * norm(cur.L) + decay;
        const cd dR = pr.ER0 + pr.UN0 * norm(cur.R) + decay;

        const cd A11 = 1.0 + II * a * dL;
        const cd A22 = 1.0 + II * a * dR;
        const cd A12 = -offd;                 // = -i a J
        const cd det = A11 * A22 - A12 * A12;

        prev  = cur;
        cur.L = (A22 * bL - A12 * bR) / det;
        cur.R = (A11 * bR - A12 * bL) / det;

        // Relative change of the iterate.
        const double num = sqrt(norm(cur.L - prev.L) +
                                     norm(cur.R - prev.R));
        const double den = sqrt(norm(cur.L) + norm(cur.R));
        if (num <= inner_tol * den) { ++k; break; }
    }

    iters_used = k;
    return cur;
}

static Trajectory propagate(const Params& pr) {
    Trajectory tr;

    Psi    psi     = initial_state(pr.z0, pr.phi0);
    double phi_run = pr.phi0;                 // unwrapped phase accumulator
    double phi_prev= phase_difference(psi);

    const long   nsteps = static_cast<long>(llround(pr.t_end / pr.dt));
    const double two_J  = 2.0 * pr.J;

    auto record = [&](double t) {
        tr.t_ps.push_back(t);
        tr.z.push_back(population_imbalance(psi));
        tr.phi.push_back(phi_run);
        // Lambda(t) = U N_T(t) / (2J).  N_T(t) comes from the propagated
        // wavefunction, so the exp(-t/tau) decay is measured
        tr.Lambda_t.push_back(pr.UN0 * total_population(psi) / two_J);
        tr.N_T.push_back(total_population(psi));
    };

    record(0.0);

    for (long n = 1; n <= nsteps; ++n) {
        int iters = 0;
        psi = cn_step(psi, pr, pr.dt, iters);

        tr.total_inner_iters += static_cast<size_t>(iters);
        tr.max_inner_iters    = max(tr.max_inner_iters, iters);
        ++tr.n_steps;
        
        const double phi_now = phase_difference(psi);
        phi_run += wrap_pi(phi_now - phi_prev);
        phi_prev = phi_now;

        if (n % pr.out_every == 0 || n == nsteps) record(n * pr.dt);
    }

    return tr;
}

static void write_csv(const string& filename, const Trajectory& tr) {
    FILE* f = fopen(filename.c_str(), "w");
    if (!f) { printf("    ERROR   : cannot open %s\n", filename.c_str()); return; }
    fprintf(f, "t_ps,z,phi,Lambda_t\n");
    for (size_t i = 0; i < tr.t_ps.size(); ++i) {
        fprintf(f, "%.6f,%.10f,%.10f,%.6f\n",
                     tr.t_ps[i], tr.z[i], -tr.phi[i], tr.Lambda_t[i]);
    }
    fclose(f);
}


// ---------------------------------------------------------------------------
//  Self-trapping threshold (paper, main text):
//      z* = (4J / U N_T) * sqrt( U N_T / (2J) - 1 )
//  Returns 2.0 (an unreachable sentinel) when Lambda <= 1.
// ---------------------------------------------------------------------------
static double z_star(double J, double UN0) {
    const double Lambda = UN0 / (2.0 * J);
    if (Lambda <= 1.0) return 2.0;
    return (4.0 * J / UN0) * sqrt(Lambda - 1.0);
}


int main() {
    printf(" Polariton bosonic Josephson junction\n");
    const vector<Params> presets = {
        //   J     EL0    ER0    UN0   tau     z0     phi0  t_end  dt     out
        { "fig1_rabi",
          "Fig. 1c  Rabi oscillations",
            0.1,  0.00,  0.00,  0.00,  30.0,  0.45,  0.0,  80.0, 0.0001,  20 },

        { "fig1_ac_josephson",
          "Fig. 1f  a.c. Josephson effect ",
            0.1, 0.35,  0.00,  0.00,  30.0,  0.20,  0.0,  80.0, 0.0001,  20 },

        { "fig2_anharmonic",
          "Fig. 2c  Anharmonic oscillations",
            0.1,  0.00,  0.00,  1.20,  30.0,  +0.62,  0.0,  80.0, 0.0001,  20 },

        { "fig3_selftrapping",
          "Fig. 3c  Macroscopic self-trapping -> pi-oscillations",
            0.1,  0.00,  0.00,  1.1,  30.0,  0.98,  0.0,  80.0, 0.0001,  20 },
    };

    for (const Params& pr : presets) {
        printf("--- %s ---\n", pr.tag.c_str());
        printf("    %s\n", pr.label.c_str());
        printf("    physical: J=%.2f meV  U*N_T(0)=%.2f meV  tau=%.0f ps  "
                    "deps=%+.2f meV  z0=%+.2f\n",
                    pr.J, pr.UN0, pr.tau_ps, pr.EL0 - pr.ER0, pr.z0);
        printf("    numerics: dt=%.4f ps  steps=%ld  Lambda0=%.3f  "
                    "hbar/(2J)=%.3f ps\n",
                    pr.dt, static_cast<long>(llround(pr.t_end / pr.dt)),
                    pr.UN0 / (2.0 * pr.J), HBAR_meV_ps / (2.0 * pr.J));

        const double zs = z_star(pr.J, pr.UN0);
        if (zs <= 1.0) {
            const bool above = fabs(pr.z0) > zs;
            printf("z*: %.3f  -- |z0| is %s => %s\n", zs,
                        above ? "ABOVE " : "below ",
                        above ? "self-trapping" : "oscillation through z=0");
        } else {
            printf("z*: Lambda <= 1, no self-trapping possible.\n");
        }

        const Trajectory tr = propagate(pr);

        double zmin = 1e99, zmax = -1e99, zsum = 0.0;
        for (double zk : tr.z) { zmin = min(zmin, zk);
                                 zmax = max(zmax, zk);
                                 zsum += zk; }
        const double zmean    = zsum / static_cast<double>(tr.z.size());
        const double phi_final= tr.phi.back();

        // Norm check against the analytic decay.
        double norm_err = 0.0;
        for (size_t i = 0; i < tr.t_ps.size(); ++i) {
            const double an = exp(-tr.t_ps[i] / pr.tau_ps);
            norm_err = max(norm_err, fabs(tr.N_T[i] - an) / an);
        }
        printf("    result  : z in [%+.3f, %+.3f]  <z>=%+.3f  "
                    "phi_final = %+.2f rad (%+.2f pi)\n",
                    zmin, zmax, zmean, phi_final, phi_final / PI);
        printf("    inner   : mean %.2f corrector iters/step  (max %d)\n",
                    static_cast<double>(tr.total_inner_iters) /
                    static_cast<double>(tr.n_steps), tr.max_inner_iters);
        printf("    norm    : max rel. dev. from exp(-t/tau) = %.2e\n", norm_err);

        const string fname = OUT_PREFIX + pr.tag + ".csv";
        write_csv(fname, tr);
        printf("    wrote   : %s  (%zu rows)\n\n", fname.c_str(), tr.t_ps.size());
    }

    printf("CSV columns: t_ps, z, phi (unwrapped), Lambda_t.\n");
    return 0;
}