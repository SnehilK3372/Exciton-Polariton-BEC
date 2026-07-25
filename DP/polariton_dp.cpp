
#define _USE_MATH_DEFINES

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#include <algorithm>
using namespace std;


static constexpr double HBAR_meV_ps = 0.6582119569;// hbar in meV*ps
// State vector: (z, phi)
struct State{
    double z;
    double phi;
};

// Experimental inputs
struct PhysicalParams{
    double J_meV;          
    double UNT0_meV;       
    double tau_ps;
    double deps_meV;       
    double z0;             
    double phi0;           
    double t_end_ps;      
    string tag;
    string caption;   
};

// Dimensionless bundle
struct DimlessParams{
    double Lambda0;   // U N_T(0) / (2J)          initial interaction/coupling
    double gamma;     // (hbar/2J) / tau          scaled loss rate
    double deps_norm; // (E_L^0 - E_R^0)/(2J)     scaled detuning
    double s_end;     // t_end / (hbar/2J)        scaled integration length
    double tauJ_ps;   // hbar/(2J), for reporting t in ps
};

DimlessParams to_dimless(const PhysicalParams& p){
    DimlessParams d;
    d.tauJ_ps   = HBAR_meV_ps/ (2.0 * p.J_meV);
    d.Lambda0   = p.UNT0_meV/ (2.0 * p.J_meV);
    d.gamma     = d.tauJ_ps/ p.tau_ps;
    d.deps_norm = p.deps_meV/ (2.0 * p.J_meV);
    d.s_end     = p.t_end_ps/ d.tauJ_ps;
    return d;
}

// Self-trapping threshold on z(0). Above z*, the trajectory is trapped;
double self_trap_threshold(double Lambda){
    if (Lambda <= 1.0) return 2.0;                // no self-trapping possible
    return (2.0 / Lambda) * sqrt(Lambda - 1.0);
}


static inline State rhs(double s, const State& y, const DimlessParams& d){
    const double z_clamped = max(-1.0 + 1e-12, min(+1.0 - 1e-12, y.z));
    
    const double root = sqrt(1.0 - z_clamped * z_clamped);
    const double Lambda_s  = d.Lambda0 * exp(-d.gamma * s);

    State f;
    f.z = root * sin(y.phi);
    f.phi = -(d.deps_norm + Lambda_s * y.z + (y.z / root) * cos(y.phi));
    return f;
}

static inline double hamiltonian(const State& y, double Lambda){
    const double zc = max(-1.0 + 1e-12, min(+1.0 - 1e-12, y.z));
    return -0.5 * Lambda * y.z * y.z + sqrt(1.0 - zc * zc) * cos(y.phi);
}


// Dormand-Prince 5(4) Butcher tableau
namespace dp54{
    //c_i
    constexpr double c2 = 1.0/5, c3 = 3.0/10, c4 = 4.0/5, c5 = 8.0/9, c6 = 1.0, c7 = 1.0;

    //weights a_ij
    constexpr double a21 =1.0/5;
    constexpr double a31 = 3.0/40, a32 = 9.0/40;
    constexpr double a41 = 44.0/45, a42 = -56.0/15, a43 = 32.0/9;
    constexpr double a51 = 19372.0/6561, a52 =-25360.0/2187, a53 = 64448.0/6561, a54 = -212.0/729;
    constexpr double a61 = 9017.0/3168, a62 = -355.0/33, a63 = 46732.0/5247, a64 = 49.0/176, a65 = -5103.0/18656;
    constexpr double a71 = 35.0/384, a72 = 0.0, a73 = 500.0/1113, a74 = 125.0/192, a75 = -2187.0/6784, a76 = 11.0/84;

    // 5th-order weights b_i
    constexpr double b1 = 35.0/384, b3 = 500.0/1113, b4 = 125.0/192, b5 =-2187.0/6784, b6 = 11.0/84;

    // Error coefficients e_i = b_i - b*_i (b* = embedded 4th-order weights)
    constexpr double e1 = 71.0/57600, e3 = -71.0/16695, e4 = 71.0/1920, e5 =-17253.0/339200, e6 = 22.0/525, e7 = -1.0/40;
}

struct Trajectory{
    vector<double> t_ps;              // time in ps
    vector<State>  y;                 // (z, phi)
    vector<double> Lambda_of_t;       // Lambda(t) at each recorded point
    size_t rejected_steps = 0;        // diagnostic
};

Trajectory integrate(const State& y0, const DimlessParams& d, double rtol = 1e-9, double atol = 1e-11, double h_init = 1e-3){
    Trajectory tr;
    double s = 0.0;
    double h = h_init;
    State  y = y0;

    tr.t_ps.push_back(s * d.tauJ_ps);
    tr.y.push_back(y);
    tr.Lambda_of_t.push_back(d.Lambda0);

    constexpr double SAFETY = 0.9, FAC_MIN = 0.2, FAC_MAX = 5.0, H_MIN = 1e-12;

    State k1 = rhs(s, y, d);

    while (s < d.s_end){
        if (s + h > d.s_end) h = d.s_end - s;

        auto step = [&](double c, const State& y_stage){
            return rhs(s + c * h, y_stage, d);
        };

        State k2 = step(dp54::c2,{ y.z + h*(dp54::a21 * k1.z), y.phi + h*(dp54::a21 * k1.phi) });

        State k3 = step(dp54::c3,{
            y.z   + h * (dp54::a31 * k1.z   + dp54::a32 * k2.z),
            y.phi + h * (dp54::a31 * k1.phi + dp54::a32 * k2.phi) });

        State k4 = step(dp54::c4,{
            y.z   + h * (dp54::a41 * k1.z   + dp54::a42 * k2.z   + dp54::a43 * k3.z),
            y.phi + h * (dp54::a41 * k1.phi + dp54::a42 * k2.phi + dp54::a43 * k3.phi) });

        State k5 = step(dp54::c5,{
            y.z   + h * (dp54::a51 * k1.z   + dp54::a52 * k2.z + dp54::a53 * k3.z   + dp54::a54 * k4.z),
            y.phi + h * (dp54::a51 * k1.phi + dp54::a52 * k2.phi + dp54::a53 * k3.phi + dp54::a54 * k4.phi) });

        State k6 = step(dp54::c6,{
            y.z   + h * (dp54::a61 * k1.z   + dp54::a62 * k2.z + dp54::a63 * k3.z   + dp54::a64 * k4.z + dp54::a65 * k5.z),
            y.phi + h * (dp54::a61 * k1.phi + dp54::a62 * k2.phi + dp54::a63 * k3.phi + dp54::a64 * k4.phi + dp54::a65 * k5.phi) });

        // 5th-order solution (weights b_i == a7_i)
        State y_new ={
            y.z   + h * (dp54::a71 * k1.z   + dp54::a73 * k3.z + dp54::a74 * k4.z + dp54::a75 * k5.z + dp54::a76 * k6.z),
            y.phi + h * (dp54::a71 * k1.phi + dp54::a73 * k3.phi + dp54::a74 * k4.phi + dp54::a75 * k5.phi + dp54::a76 * k6.phi) };

        State k7 = step(dp54::c7, y_new);        // FSAL: becomes next k1 if accepted

        // embedded error estimate  err = h * sum (b_i - b*_i) k_i

        const double err_z = h * ( dp54::e1 * k1.z + dp54::e3 * k3.z + dp54::e4 * k4.z + dp54::e5 * k5.z + dp54::e6 * k6.z + dp54::e7 * k7.z );
        const double err_p = h * ( dp54::e1 * k1.phi + dp54::e3 * k3.phi + dp54::e4 * k4.phi + dp54::e5 * k5.phi + dp54::e6 * k6.phi + dp54::e7 * k7.phi );

        // Mixed abs/rel tolerance, RMS across components
        const double sc_z = atol + rtol * max(fabs(y.z),   fabs(y_new.z));
        const double sc_p = atol + rtol * max(fabs(y.phi), fabs(y_new.phi));
        const double err  = sqrt(0.5 * ( (err_z / sc_z) * (err_z / sc_z)+ (err_p / sc_p) * (err_p / sc_p) ));

        if (err <= 1.0 || h <= H_MIN){
            // accept
            s += h;
            y = y_new;
            tr.t_ps.push_back(s * d.tauJ_ps);
            tr.y.push_back(y);
            tr.Lambda_of_t.push_back(d.Lambda0 * exp(-d.gamma * s));
            k1 = k7;                                                    // FSAL
            const double fac = (err == 0.0) ? FAC_MAX : SAFETY * pow(err, -0.2);
            h *= min(FAC_MAX, max(FAC_MIN, fac));
        } else{
            // reject: shrink h and retry
            tr.rejected_steps++;
            const double fac = SAFETY * pow(err, -0.2);
            h *= min(1.0, max(FAC_MIN, fac));
        }
    }
    return tr;
}

void write_csv(const string& filename, const Trajectory& tr){
    FILE* f = fopen(filename.c_str(), "w");
    fprintf(f, "t_ps,z,phi,Lambda_t\n");
    for (size_t i = 0; i < tr.t_ps.size(); ++i){
        fprintf(f, "%.6f,%.10f,%.10f,%.6f\n",
                     tr.t_ps[i], tr.y[i].z, -tr.y[i].phi, tr.Lambda_of_t[i]);
    }
    fclose(f);
}



int main(){

    printf("[RUNS]\n\n");

    // Input Parameters
    const vector<PhysicalParams> runs={
        // J     UNT0   tau    deps    z0    phi0   t_end  tag                  caption
       {0.1,  0.0,   30.0,   0.00,  +0.45,  0.0,   80.0,  "fig1_rabi",          "Fig. 1c  Rabi oscillations (z0 = +0.45)"},
       {0.1,  0.0,   30.0,  0.35,  0.20,   0.0,  80.0,  "fig1_ac_josephson",  "Fig. 1f  a.c. Josephson  (z0 = 0.20, deps = 0.35 meV)"},
       {0.1,  1.2,  30.0,   0.00,  +0.62,  0.0,   80.0,  "fig2_anharmonic",    "Fig. 2   anharmonic oscillations (Lambda0 = 6, below z*)"},
       {0.1,  1.1,  30.0,    0.00,  0.98,   0.0,   80.0,  "fig3_selftrapping",  "Fig. 3   macroscopic self-trapping (z0 = +0.95, above z*)"}
    };

    for (const auto& p : runs){
        const DimlessParams d = to_dimless(p);
        const double zt = self_trap_threshold(d.Lambda0);
        const bool above = fabs(p.z0) > zt;

        printf("--- %s ---\n", p.tag.c_str());
        printf("    %s\n", p.caption.c_str());
        printf("    physical: J=%.2f meV  U*N_T(0)=%.2f meV  tau=%.0f ps  " "deps=%+.2f meV  z0=%+.2f\n", p.J_meV, p.UNT0_meV, p.tau_ps, p.deps_meV, p.z0);
        printf("    dimless : Lambda0=%.3f  gamma=%.4f  deps_norm=%+.3f" "tauJ=%.3f ps  s_end=%.2f\n", d.Lambda0, d.gamma, d.deps_norm, d.tauJ_ps, d.s_end);

        if (d.Lambda0 > 1.0){
            printf(" z*: %.4f  ->  |z0|=%.2f is %s  (predict %s)\n", zt, fabs(p.z0), above ? "ABOVE " : "below ", above ? "self-trapping" : "oscillation through z=0");
            
        } else{
            printf(" z* : Lambda <= 1, no self-trapping possible.\n");
        }

        const Trajectory tr = integrate({p.z0, p.phi0}, d);

        double zmin = 1e99, zmax = -1e99, zsum = 0.0;

        for (const auto& yk : tr.y){ 
            zmin = min(zmin, yk.z);
            zmax = max(zmax, yk.z);
            zsum += yk.z; 
        }
        const double zmean = zsum / static_cast<double>(tr.y.size());
        const double phi_final = tr.y.back().phi;

        printf("    result  : z in [%+.3f, %+.3f]  <z>=%+.3f  ""phi_final = %+.2f rad (%+.2f pi)\n", zmin, zmax, zmean, phi_final, phi_final / M_PI);
        printf("    steps   : accepted %zu  rejected %zu\n", tr.t_ps.size() - 1, tr.rejected_steps);
        const string fname = p.tag + ".csv";
        write_csv(fname, tr);
        printf("    wrote   : %s\n\n", fname.c_str());
    }

    printf("CSV columns: t_ps, z, phi, Lambda_t.\n");
    return 0;
}
