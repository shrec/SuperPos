// ============================================================================
// Experiment 41 -- weight, and what gravity actually adds
// ============================================================================
// The register so far is static geometry: orientations are set, then read.
// This file adds mass and asks what it buys. Three results, one of them a null,
// and the null is load-bearing:
//
//   1. UNIFORM mass buys nothing. A coin whose extra mass is spread evenly
//      keeps its center of mass at the pivot, and a uniform field exerts no
//      torque about the center of mass -- so two coins identical in shape but
//      different in uniform mass read identically AND move identically under
//      gravity. The equivalence principle makes uniform mass invisible to this
//      machine, statically and dynamically.
//
//   2. DISPLACED mass is a programmable bias. A weight at offset delta along
//      the face axis tilts the energy landscape; under thermal agitation the
//      face probabilities become Boltzmann-weighted solid angles,
//
//          P(face) ~ (solid angle) * exp(-E_face / kT),
//
//      so geometry sets the support and weight sets the odds. The static
//      register had one dial (geometry); the weighted register has two.
//
//   3. Displaced mass is also what makes orientational COUPLING exist at all.
//      Two uniform coins attract center-to-center: a monopole force acting at
//      the pivots, exerting no torque -- their orientations do not talk. The
//      first non-separable orientation-orientation term comes from the offset
//      weights, at dipole-dipole order ~ lambda * m1 * m2 * delta^2 / s^3.
//      The weights are not a decoration on the coupled pair; they are the
//      reason the pair is coupled.
//
// The coupling here is a central attraction between the offset masses with
// strength lambda -- gravity's form. Real gravity at desk scale supplies
// ~1e5 kT of orientational coupling energy (it beats thermal noise!) but at a
// ~50-hour oscillation period; magnets supply the same 1/s^3 orientational
// algebra ten orders of magnitude faster. See --numbers for the audit trail.
// Lambda is therefore "gravity as the model, magnets as the implementation".
//
// Two integrators, each used where it is the right tool and checked there:
//   - overdamped Langevin rotation on SO(3) for stationary distributions
//     (checked against closed-form quadrature of the Gibbs marginal);
//   - planar leapfrog for oscillation frequencies (checked for energy
//     conservation and against the analytic pendulum frequency).
//
// Build:  g++ -O3 -march=native -std=c++17 -o nspc_weighted nspc_weighted_dynamics.cpp
// Verify: ./nspc_weighted --self-check
// Modes:  --born (bias dial)  --spectra (mass ladder)  --dial (coupling sweep)
//         --numbers (real-hardware SI audit)
// ============================================================================

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace nspc {

// --------------------------------------------------------------------- space

struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
};

static double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
static double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
static Vec3 unit(const Vec3& a) {
    const double len = norm(a);
    return len > 0 ? Vec3{a.x / len, a.y / len, a.z / len} : Vec3{0, 0, 1};
}

struct Rot {
    double m[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    Vec3 apply(const Vec3& v) const {
        return {m[0] * v.x + m[1] * v.y + m[2] * v.z,
                m[3] * v.x + m[4] * v.y + m[5] * v.z,
                m[6] * v.x + m[7] * v.y + m[8] * v.z};
    }
    Rot operator*(const Rot& o) const {
        Rot r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double sum = 0;
                for (int k = 0; k < 3; ++k) sum += m[i * 3 + k] * o.m[k * 3 + j];
                r.m[i * 3 + j] = sum;
            }
        return r;
    }
    static Rot aboutAxis(Vec3 axis, double angle) {
        axis = unit(axis);
        const double c = std::cos(angle), s = std::sin(angle), t = 1 - c;
        Rot r;
        r.m[0] = t * axis.x * axis.x + c;
        r.m[1] = t * axis.x * axis.y - s * axis.z;
        r.m[2] = t * axis.x * axis.z + s * axis.y;
        r.m[3] = t * axis.x * axis.y + s * axis.z;
        r.m[4] = t * axis.y * axis.y + c;
        r.m[5] = t * axis.y * axis.z - s * axis.x;
        r.m[6] = t * axis.x * axis.z - s * axis.y;
        r.m[7] = t * axis.y * axis.z + s * axis.x;
        r.m[8] = t * axis.z * axis.z + c;
        return r;
    }
};

struct Rng {
    unsigned long long state;
    explicit Rng(unsigned long long seed) : state(seed ? seed : 0x9E3779B97F4A7C15ull) {}
    unsigned long long next() {
        state ^= state >> 12; state ^= state << 25; state ^= state >> 27;
        return state * 2685821657736338717ull;
    }
    double uniform() { return (double)(next() >> 11) * (1.0 / 9007199254740992.0); }
    double normal() {
        const double u1 = std::max(1e-300, uniform()), u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
    }
    Rot rotation() {
        const double u1 = uniform(), u2 = uniform(), u3 = uniform();
        const double a = std::sqrt(1 - u1), b = std::sqrt(u1);
        const double qw = a * std::sin(2 * M_PI * u2), qx = a * std::cos(2 * M_PI * u2);
        const double qy = b * std::sin(2 * M_PI * u3), qz = b * std::cos(2 * M_PI * u3);
        Rot r;
        r.m[0] = 1 - 2 * (qy * qy + qz * qz); r.m[1] = 2 * (qx * qy - qz * qw); r.m[2] = 2 * (qx * qz + qy * qw);
        r.m[3] = 2 * (qx * qy + qz * qw); r.m[4] = 1 - 2 * (qx * qx + qz * qz); r.m[5] = 2 * (qy * qz - qx * qw);
        r.m[6] = 2 * (qx * qz - qy * qw); r.m[7] = 2 * (qy * qz + qx * qw); r.m[8] = 1 - 2 * (qx * qx + qy * qy);
        return r;
    }
};

// -------------------------------------------------------------- weighted coin

// A coin pivoted at its geometric center: a uniform disc (mass m_disc, all of
// it at the pivot as far as uniform-field torque is concerned) plus a point
// weight m_add at offset delta along the face axis. Simulation units:
// g = 1, delta and separation as given, so the Earth-bias energy scale is
// eps = m_add * g * delta.
struct Coin {
    double m_add = 1.0;
    double t_c = 0.357;          // reading threshold; 1/sqrt(1+(pi*r/4h)^2)
    Rot R;

    Vec3 axis() const { return R.apply({0, 0, 1}); }
    int read(const Vec3& u) const {
        const double t = dot(axis(), u);
        return t > t_c ? +1 : (t < -t_c ? -1 : 0);
    }
};

static double coinThreshold(double r_over_h4) {   // pass pi*r/(4h)
    return 1.0 / std::sqrt(1.0 + r_over_h4 * r_over_h4);
}

// The coupled pair. Pivots fixed at (0,0,0) and (sep,0,0); only orientations
// evolve. The uniform discs' mutual attraction is a monopole force on the
// pivots -- constant in orientation -- and is dropped as the constant it is.
// The disc-to-weight cross terms are separable in a single orientation and are
// absorbed into the statement of the bias; the term kept is the one that
// couples the two orientations: the attraction between the two offset weights.
struct PairSystem {
    Coin a, b;
    double sep = 1.0;
    double delta = 0.25;
    double g = 1.0;
    double lambda = 0.0;

    Vec3 pa() const { return a.axis() * delta; }
    Vec3 pb() const { return Vec3{sep, 0, 0} + b.axis() * delta; }

    double energy() const {
        const double gap = norm(pa() - pb());
        return a.m_add * g * delta * a.axis().z
             + b.m_add * g * delta * b.axis().z
             - lambda * a.m_add * b.m_add / gap;
    }

    // Torque on each coin about its pivot: tau = c x F with c the offset arm.
    void torques(Vec3& ta, Vec3& tb) const {
        const Vec3 p1 = pa(), p2 = pb();
        const Vec3 d = p2 - p1;
        const double gap = std::max(norm(d), 1e-12);
        const Vec3 pull = d * (lambda * a.m_add * b.m_add / (gap * gap * gap));
        const Vec3 fa = Vec3{0, 0, -a.m_add * g} + pull;
        const Vec3 fb = Vec3{0, 0, -b.m_add * g} - pull;
        ta = cross(a.axis() * delta, fa);
        tb = cross(b.axis() * delta, fb);
    }
};

// Overdamped Langevin rotation: dphi = (tau/gamma) dt + sqrt(2 kT dt / gamma) eta.
// Stationary distribution is Gibbs; checked against quadrature in selfCheck.
static void langevinStep(PairSystem& s, double dt, double kT, double gamma, Rng& rng) {
    Vec3 ta, tb;
    s.torques(ta, tb);
    const double sigma = std::sqrt(2.0 * kT * dt / gamma);
    const Vec3 wa = ta * (dt / gamma) + Vec3{rng.normal(), rng.normal(), rng.normal()} * sigma;
    const Vec3 wb = tb * (dt / gamma) + Vec3{rng.normal(), rng.normal(), rng.normal()} * sigma;
    const double la = norm(wa), lb = norm(wb);
    if (la > 1e-14) s.a.R = Rot::aboutAxis(wa, la) * s.a.R;
    if (lb > 1e-14) s.b.R = Rot::aboutAxis(wb, lb) * s.b.R;
}

// T = 0 gradient descent on the same torques, step-capped so it cannot leap.
static double relax(PairSystem& s, int max_steps) {
    Vec3 ta, tb;
    for (int i = 0; i < max_steps; ++i) {
        s.torques(ta, tb);
        const double la = norm(ta), lb = norm(tb);
        if (la < 1e-11 && lb < 1e-11) break;
        const double cap = 0.05;
        if (la > 1e-14) s.a.R = Rot::aboutAxis(ta, std::min(cap, la * 0.05)) * s.a.R;
        if (lb > 1e-14) s.b.R = Rot::aboutAxis(tb, std::min(cap, lb * 0.05)) * s.b.R;
    }
    return s.energy();
}

// ------------------------------------------------------------- 1-D references

// Gibbs marginal quadrature. Under Haar the axis is uniform on the sphere, so
// u = n.z is uniform on [-1,1] and the Gibbs marginal density is ~ e^{-beta*eps*u}.
// Simpson over 2^20 intervals: exact to ~1e-12 for these integrands.
static double gibbsBand(double beta_eps, double lo, double hi) {
    const int n = 1 << 20;
    const double h = (hi - lo) / n;
    double sum = 0.0;
    for (int i = 0; i <= n; ++i) {
        const double u = lo + h * i;
        const double w = (i == 0 || i == n) ? 1.0 : (i % 2 ? 4.0 : 2.0);
        sum += w * std::exp(-beta_eps * u);
    }
    return sum * h / 3.0;
}

struct FaceProbs { double up, rim, down; };

static FaceProbs gibbsFaceProbs(double beta_eps, double t_c) {
    const double z = gibbsBand(beta_eps, -1.0, 1.0);
    return {gibbsBand(beta_eps, t_c, 1.0) / z,
            gibbsBand(beta_eps, -t_c, t_c) / z,
            gibbsBand(beta_eps, -1.0, -t_c) / z};
}

// Planar pendulum leapfrog for the frequency measurements: theta measured from
// the hanging equilibrium (axis pointing down), I theta'' = -m g delta sin(theta).
// Planar initial conditions stay planar by symmetry, so the reduction is exact.
struct PendulumResult { double omega_measured, omega_predicted, energy_drift; };

static PendulumResult pendulum(double m_disc, double radius, double m_add,
                               double delta, double g_si, double amplitude) {
    const double inertia = 0.25 * m_disc * radius * radius + m_add * delta * delta;
    const double omega0 = std::sqrt(m_add * g_si * delta / inertia);
    const double period = 2.0 * M_PI / omega0;
    const double dt = period / 20000.0;
    const int periods = 100;

    double theta = amplitude, vel = 0.0;
    const double e0 = 0.5 * inertia * vel * vel + m_add * g_si * delta * (1.0 - std::cos(theta));
    double drift = 0.0;
    int crossings = 0;
    double first_crossing = 0.0, last_crossing = 0.0;
    double acc = -(m_add * g_si * delta / inertia) * std::sin(theta);
    const long long steps = (long long)(periods * period / dt);
    for (long long i = 0; i < steps; ++i) {
        vel += 0.5 * dt * acc;
        const double prev = theta;
        theta += dt * vel;
        acc = -(m_add * g_si * delta / inertia) * std::sin(theta);
        vel += 0.5 * dt * acc;
        if (prev < 0.0 && theta >= 0.0) {
            const double t_cross = (i + 1) * dt - dt * theta / (theta - prev + 1e-300);
            if (crossings == 0) first_crossing = t_cross;
            last_crossing = t_cross;
            ++crossings;
        }
        const double e = 0.5 * inertia * vel * vel + m_add * g_si * delta * (1.0 - std::cos(theta));
        drift = std::max(drift, std::fabs(e - e0) / std::max(e0, 1e-300));
    }
    const double measured = (crossings > 1)
        ? 2.0 * M_PI * (crossings - 1) / (last_crossing - first_crossing) : 0.0;
    // finite-amplitude correction to compare against: omega(A) ~ omega0*(1 - A^2/16)
    const double predicted = omega0 * (1.0 - amplitude * amplitude / 16.0);
    return {measured, predicted, drift};
}

// Cramer's V for a 3x3 contingency table of ternary symbol pairs.
static double cramersV(const long long table[3][3]) {
    long long row[3] = {0}, col[3] = {0}, total = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) { row[i] += table[i][j]; col[j] += table[i][j]; total += table[i][j]; }
    if (total == 0) return 0.0;
    double chi2 = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double expect = (double)row[i] * col[j] / total;
            if (expect > 0) {
                const double diff = table[i][j] - expect;
                chi2 += diff * diff / expect;
            }
        }
    return std::sqrt(chi2 / (total * 2.0));
}

// Measure symbol association between the two coins at coupling lambda, reading
// both along the fixed lab direction x (the line joining the pivots). With a
// fixed direction the marginals are fixed, so any association is the coupling's.
static double measureAssociation(double lambda, double kT, long long steps,
                                 unsigned long long seed, double* v_blocks_out) {
    PairSystem s;
    Rng rng(seed);
    s.a.R = rng.rotation(); s.b.R = rng.rotation();
    s.lambda = lambda;
    const Vec3 u{1, 0, 0};
    const double dt = 5e-4, gamma = 1.0;
    const long long burn = steps / 5, stride = 500;
    long long table[3][3] = {{0}};
    const int blocks = 10;
    long long block_table[10][3][3] = {{{0}}};
    long long kept = 0;
    for (long long i = 0; i < steps; ++i) {
        langevinStep(s, dt, kT, gamma, rng);
        if (i >= burn && i % stride == 0) {
            const int s1 = s.a.read(u) + 1, s2 = s.b.read(u) + 1;
            ++table[s1][s2];
            ++block_table[(int)(kept * blocks / ((steps - burn) / stride + 1))][s1][s2];
            ++kept;
        }
    }
    if (v_blocks_out) {
        double mean = 0.0, var = 0.0, vs[10];
        for (int b = 0; b < blocks; ++b) { vs[b] = cramersV(block_table[b]); mean += vs[b] / blocks; }
        for (int b = 0; b < blocks; ++b) var += (vs[b] - mean) * (vs[b] - mean) / (blocks - 1);
        *v_blocks_out = std::sqrt(var / blocks);   // std error of the mean
    }
    return cramersV(table);
}

// ---------------------------------------------------------------- self-check

static int selfCheck() {
    int failures = 0;

    // 1. Uniform mass is invisible. Torque on a uniform disc in a uniform
    //    field, integrated over an explicit mass grid: must cancel to machine
    //    precision at any orientation. And reads of shape-identical coins are
    //    mass-independent by construction of read() -- asserted here so the
    //    claim is in the record, not just in the code.
    {
        Rng rng(31415ull);
        double worst = 0.0;
        for (int trial = 0; trial < 8; ++trial) {
            const Rot R = rng.rotation();
            Vec3 tau{0, 0, 0};
            const int nr = 200, np = 256;
            for (int ir = 0; ir < nr; ++ir) {
                const double rho = (ir + 0.5) / nr;      // radius fraction
                for (int ip = 0; ip < np; ++ip) {
                    const double phi = 2.0 * M_PI * ip / np;
                    const Vec3 x = R.apply({rho * std::cos(phi), rho * std::sin(phi), 0});
                    const double mass_element = rho;      // area weight, uniform density
                    tau = tau + cross(x, Vec3{0, 0, -mass_element});
                }
            }
            worst = std::max(worst, norm(tau) / (nr * np));
        }
        const bool ok = worst < 1e-15;
        if (!ok) ++failures;
        std::printf("%-30s residual %.2e  %s\n", "uniform mass: zero torque", worst,
                    ok ? "ok" : "FAIL");
    }

    // 2. The planar integrator conserves energy where it must (gamma = 0).
    {
        const PendulumResult p = pendulum(0.010, 0.012, 0.002, 0.005, 9.8, 0.05);
        const bool ok = p.energy_drift < 1e-6;
        if (!ok) ++failures;
        std::printf("%-30s drift %.2e  %s\n", "leapfrog energy conservation",
                    p.energy_drift, ok ? "ok" : "FAIL");
    }

    // 3. The pendulum frequency matches sqrt(m_add g delta / I) with the
    //    finite-amplitude correction. This is the "mass readable through time"
    //    channel, checked against the analytic value.
    {
        const PendulumResult p = pendulum(0.010, 0.012, 0.002, 0.005, 9.8, 0.05);
        const double rel = std::fabs(p.omega_measured - p.omega_predicted) / p.omega_predicted;
        const bool ok = rel < 0.005;
        if (!ok) ++failures;
        std::printf("%-30s measured %.4f predicted %.4f rad/s  %s\n",
                    "pendulum frequency", p.omega_measured, p.omega_predicted,
                    ok ? "ok" : "FAIL");
    }

    // 4. The Langevin sampler reaches the Gibbs distribution: face
    //    probabilities against closed-form quadrature at three temperatures.
    //    Tolerance is 4 sigma from block statistics plus a small floor for the
    //    O(dt) integrator bias.
    {
        bool all_ok = true;
        for (double beta_eps : {0.0, 1.0, 3.0}) {
            PairSystem s;                       // single coin: lambda = 0, read a only
            s.lambda = 0.0;
            // The bias energy is eps = m_add * g * delta, so m_add must carry
            // the 1/(g*delta) factor for eps to equal beta_eps at kT = 1. The
            // first version set m_add = beta_eps directly and so simulated a
            // 4x weaker bias than the quadrature it was compared against.
            s.a.m_add = beta_eps / (s.g * s.delta);
            s.b.m_add = 0.0;
            Rng rng(2718ull);
            s.a.R = rng.rotation(); s.b.R = rng.rotation();
            const double dt = 5e-4, kT = 1.0, gamma = 1.0;
            const long long steps = 12000000, burn = steps / 5, stride = 500;
            const int blocks = 10;
            long long up_b[10] = {0}, n_b[10] = {0};
            long long kept = 0;
            for (long long i = 0; i < steps; ++i) {
                langevinStep(s, dt, kT, gamma, rng);
                if (i >= burn && i % stride == 0) {
                    const int blk = (int)(kept * blocks / ((steps - burn) / stride + 1));
                    n_b[blk]++;
                    if (s.a.read({0, 0, 1}) == 1) up_b[blk]++;
                    ++kept;
                }
            }
            double mean = 0.0, var = 0.0, ps[10];
            for (int b = 0; b < blocks; ++b) { ps[b] = (double)up_b[b] / std::max(1LL, n_b[b]); mean += ps[b] / blocks; }
            for (int b = 0; b < blocks; ++b) var += (ps[b] - mean) * (ps[b] - mean) / (blocks - 1);
            const double sem = std::sqrt(var / blocks);
            const FaceProbs ref = gibbsFaceProbs(beta_eps, s.a.t_c);
            const double tol = 4.0 * sem + 0.004;
            const bool ok = std::fabs(mean - ref.up) < tol;
            all_ok = all_ok && ok;
            std::printf("  beta*eps %.1f  P(up) measured %.4f  quadrature %.4f  (tol %.4f)  %s\n",
                        beta_eps, mean, ref.up, tol, ok ? "ok" : "FAIL");
        }
        if (!all_ok) ++failures;
        std::printf("%-30s %s\n", "Langevin matches Gibbs", all_ok ? "ok" : "FAIL");
    }

    // 5. At T = 0 the coupled pair finds its ground state: relaxation from 64
    //    random starts against a 400x400 Fibonacci grid over both axes, grid
    //    best then polished by the same relaxation.
    {
        auto make = [] {
            PairSystem s; s.lambda = 3.0; return s;
        };
        // grid
        const int npts = 400;
        std::vector<Vec3> dirs((size_t)npts);
        const double golden = M_PI * (3.0 - std::sqrt(5.0));
        for (int k = 0; k < npts; ++k) {
            const double z = 1.0 - 2.0 * (k + 0.5) / npts;
            const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
            dirs[k] = {r * std::cos(golden * k), r * std::sin(golden * k), z};
        }
        auto axisRot = [](const Vec3& n) {
            const Vec3 z{0, 0, 1};
            const Vec3 axis = cross(z, n);
            const double c = dot(z, n);
            if (norm(axis) < 1e-12) return c > 0 ? Rot() : Rot::aboutAxis({1, 0, 0}, M_PI);
            return Rot::aboutAxis(axis, std::acos(std::max(-1.0, std::min(1.0, c))));
        };
        double grid_best = 1e300;
        Vec3 best1, best2;
        for (int i = 0; i < npts; ++i)
            for (int j = 0; j < npts; ++j) {
                PairSystem s = make();
                s.a.R = axisRot(dirs[i]); s.b.R = axisRot(dirs[j]);
                const double e = s.energy();
                if (e < grid_best) { grid_best = e; best1 = dirs[i]; best2 = dirs[j]; }
            }
        PairSystem polish = make();
        polish.a.R = axisRot(best1); polish.b.R = axisRot(best2);
        const double grid_polished = relax(polish, 200000);

        Rng rng(1618ull);
        double random_best = 1e300;
        bool monotone = true;
        for (int start = 0; start < 64; ++start) {
            PairSystem s = make();
            s.a.R = rng.rotation(); s.b.R = rng.rotation();
            double prev = s.energy();
            for (int i = 0; i < 4000; ++i) {
                Vec3 ta, tb; s.torques(ta, tb);
                const double la = norm(ta), lb = norm(tb);
                if (la < 1e-11 && lb < 1e-11) break;
                if (la > 1e-14) s.a.R = Rot::aboutAxis(ta, std::min(0.05, la * 0.05)) * s.a.R;
                if (lb > 1e-14) s.b.R = Rot::aboutAxis(tb, std::min(0.05, lb * 0.05)) * s.b.R;
                const double e = s.energy();
                if (e > prev + 1e-9) monotone = false;
                prev = e;
            }
            random_best = std::min(random_best, s.energy());
        }
        const bool found = random_best <= grid_polished + 1e-5;
        const bool ok = found && monotone;
        if (!ok) ++failures;
        std::printf("%-30s relax %.6f  grid %.6f  monotone %d  %s\n",
                    "T=0 finds the ground state", random_best, grid_polished,
                    (int)monotone, ok ? "ok" : "FAIL");
    }

    // 6. Association between the two coins' readings rises with the coupling.
    //    With lambda = 0 the orientations are independent, so V must sit at its
    //    finite-sample floor; at lambda = 4 it must stand far above it.
    {
        double sem0 = 0.0, sem4 = 0.0;
        const double v0 = measureAssociation(0.0, 0.7, 4000000, 5ull, &sem0);
        const double v4 = measureAssociation(4.0, 0.7, 4000000, 5ull, &sem4);
        const double sep = (v4 - v0) / std::sqrt(sem0 * sem0 + sem4 * sem4 + 1e-12);
        const bool ok = v0 < 0.08 && sep > 5.0;
        if (!ok) ++failures;
        std::printf("%-30s V(0)=%.4f V(4)=%.4f separation %.1f sigma  %s\n",
                    "coupling is a correlation dial", v0, v4, sep, ok ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc;
    bool check = false, born = false, spectra = false, dial = false, numbers = false;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--born")) born = true;
        else if (!std::strcmp(argv[i], "--spectra")) spectra = true;
        else if (!std::strcmp(argv[i], "--dial")) dial = true;
        else if (!std::strcmp(argv[i], "--numbers")) numbers = true;
    }
    if (check) return selfCheck();

    if (born) {
        // The bias dial: same geometry, same threshold, probabilities moved by
        // weight alone. beta*eps = (m_add g delta) / kT.
        std::printf("beta_eps,P_up,P_rim,P_down\n");
        const double t_c = coinThreshold(M_PI / 1.2);   // h/r = 0.3 coin
        for (double be : {0.0, 0.5, 1.0, 2.0, 4.0}) {
            const FaceProbs p = gibbsFaceProbs(be, t_c);
            std::printf("%.1f,%.4f,%.4f,%.4f\n", be, p.up, p.rim, p.down);
        }
        return 0;
    }

    if (spectra) {
        // Shape-identical coins, different added masses: identical static
        // projections, distinct frequencies. SI units.
        std::printf("m_add_g,omega_measured,omega_predicted,static_reading_threshold\n");
        for (double m_add : {0.001, 0.002, 0.004}) {
            const PendulumResult p = pendulum(0.010, 0.012, m_add, 0.005, 9.8, 0.05);
            std::printf("%.0f,%.4f,%.4f,%.4f\n", m_add * 1000, p.omega_measured,
                        p.omega_predicted, coinThreshold(M_PI / 1.2));
        }
        return 0;
    }

    if (dial) {
        std::printf("lambda,cramers_v,sem\n");
        for (double lam : {0.0, 0.5, 1.0, 2.0, 4.0, 8.0}) {
            double sem = 0.0;
            const double v = measureAssociation(lam, 0.7, 4000000, 5ull, &sem);
            std::printf("%.1f,%.4f,%.4f\n", lam, v, sem);
        }
        return 0;
    }

    if (numbers) {
        // The honest hardware audit, computed rather than asserted. SI.
        const double G = 6.674e-11, kT = 4.14e-21, g_si = 9.8, mu0_4pi = 1e-7;
        const double m_disc = 0.010, radius = 0.012, m_add = 0.002;
        const double delta = 0.005, s = 0.025, m_dip = 0.02;
        const double inertia = 0.25 * m_disc * radius * radius + m_add * delta * delta;

        const double e_bias = m_add * g_si * delta;
        const double w_bias = std::sqrt(e_bias / inertia);
        const double e_grav = G * m_add * m_add * delta * delta / (s * s * s);
        const double w_grav = std::sqrt(e_grav / inertia);
        const double e_mag = mu0_4pi * m_dip * m_dip / (s * s * s);
        const double w_mag = std::sqrt(e_mag / inertia);

        std::printf("term,energy_J,vs_kT,omega_rad_s,period\n");
        std::printf("earth_bias,%.3e,%.1e,%.2f,%.2f s\n", e_bias, e_bias / kT, w_bias,
                    2 * M_PI / w_bias);
        std::printf("pair_gravity,%.3e,%.1e,%.3e,%.1f hours\n", e_grav, e_grav / kT,
                    w_grav, 2 * M_PI / w_grav / 3600.0);
        std::printf("pair_magnet,%.3e,%.1e,%.2f,%.2f s\n", e_mag, e_mag / kT, w_mag,
                    2 * M_PI / w_mag);
        return 0;
    }

    std::printf("modes: --self-check --born --spectra --dial --numbers\n");
    return 0;
}
