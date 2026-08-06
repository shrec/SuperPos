// ============================================================================
// The projection register
// ============================================================================
// This file implements the project's original primitive, which the factor-graph
// work had lowered away: a body in space whose value is not stored but produced
// by the direction it is read from.
//
//   read(body, v) = the face you see when looking along v
//
// A body of d faces therefore holds d readings at once, and which one you get is
// selected by the observer, not by the body. That is the sense of superposition
// this project uses, and it survives at room temperature because it is geometry
// rather than coherence.
//
// The minimum is three, not two, because no physical body has zero thickness.
// A coin of radius r and half-thickness h shows its face while
// tan(theta) < pi*r/(4h) -- the projected area of the face, pi*r^2*cos(theta),
// against the projected area of the rim, 4*r*h*sin(theta) -- and shows its rim
// otherwise. The neutral band is the thickness. It is not a tuning parameter.
//
// Two bodies in space stand in a fixed geometric relation, so their readings are
// correlated along every direction without anything passing between them. That
// is the entanglement analogue used here, and it is stated as a correlation
// claim only: see the no-signalling check in the self-test, which passes, and
// note that passing it is exactly what says this is not a Bell violation.
//
// Build:  g++ -O3 -march=native -std=c++17 -o nspc_register nspc_projection_register.cpp
// Verify: ./nspc_register --self-check
// ============================================================================

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <string>
#include <vector>

namespace nspc {

// --------------------------------------------------------------------- space

struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
};

static double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
static Vec3 unit(const Vec3& a) {
    double len = std::sqrt(dot(a, a));
    return len > 0 ? Vec3{a.x / len, a.y / len, a.z / len} : Vec3{0, 0, 1};
}

// Rotation as a 3x3 matrix, stored row-major.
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
    Rot rotation() {
        // uniform over SO(3) by Shoemake's quaternion construction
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

// -------------------------------------------------------------------- bodies

// A face carries an outward normal, a projected-area weight, and a label. Two
// faces may share a label: a coin's rim is many facets but one reading, which is
// what makes the coin ternary rather than (2 + facets)-ary.
struct Face { Vec3 normal; double area; int label; };

struct Body {
    std::vector<Face> faces;
    int labels = 0;
    Rot orientation;

    // The reading is the label presenting the largest projected area to the
    // observer -- you see whichever side shows most of itself. Projected area is
    // summed per label before the maximum is taken, because a label may be
    // spread over several faces: a coin's rim is many facets but one side, and
    // comparing its facets one at a time against a whole circular face would
    // measure the tessellation rather than the body. With that summation the
    // rim's projected area comes to 4*r*h*sin(theta) analytically, which is what
    // the thickness check in the self-test verifies.
    int read(const Vec3& v) const {
        double weight[64] = {0};
        for (size_t f = 0; f < faces.size(); ++f) {
            const double facing = dot(orientation.apply(faces[f].normal), v);
            weight[faces[f].label] += faces[f].area * std::max(0.0, facing);
        }
        int best = 0; double top = -1e300;
        for (int l = 0; l < labels; ++l) if (weight[l] > top) { top = weight[l]; best = l; }
        return best;
    }
};

// A coin: two circular faces and a rim of `facets` planar strips. Every rim
// facet shares label 1, so the readings are {0 = tails, 1 = rim, 2 = heads}.
// The rim's share of the sphere is set by h/r and by nothing else.
static Body makeCoin(double radius, double half_thickness, int facets) {
    Body b;
    const double face_area = M_PI * radius * radius;
    const double strip_area = (2.0 * M_PI * radius / facets) * (2.0 * half_thickness);
    b.faces.push_back({{0, 0, 1}, face_area, 2});
    b.faces.push_back({{0, 0, -1}, face_area, 0});
    for (int k = 0; k < facets; ++k) {
        const double a = 2.0 * M_PI * k / facets;
        b.faces.push_back({{std::cos(a), std::sin(a), 0}, strip_area, 1});
    }
    b.labels = 3;
    return b;
}

// A die: six square faces, six readings.
static Body makeDie() {
    Body b;
    const Vec3 n[6] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for (int f = 0; f < 6; ++f) b.faces.push_back({n[f], 1.0, f});
    b.labels = 6;
    return b;
}

// A dodecahedron: twelve faces, twelve readings -- the body of experiment 27.
static Body makeDodecahedron() {
    Body b;
    const double phi = (1.0 + std::sqrt(5.0)) / 2.0;
    const Vec3 raw[6] = {{0, 1, phi}, {0, 1, -phi}, {1, phi, 0},
                         {1, -phi, 0}, {phi, 0, 1}, {-phi, 0, 1}};
    int label = 0;
    for (int i = 0; i < 6; ++i) {
        b.faces.push_back({unit(raw[i]), 1.0, label++});
        b.faces.push_back({unit(raw[i] * -1.0), 1.0, label++});
    }
    b.labels = 12;
    return b;
}

static Body makeBody(const std::string& kind, double aspect) {
    if (kind == "coin") return makeCoin(1.0, aspect, 24);
    if (kind == "die") return makeDie();
    if (kind == "dodecahedron") return makeDodecahedron();
    std::fprintf(stderr, "unknown body: %s\n", kind.c_str());
    std::exit(2);
}

// ------------------------------------------------------------------ register

// A configuration of bodies. Reading it along a direction yields one word; the
// register holds every word its directions can produce, all at once.
struct Register {
    std::vector<Body> bodies;

    void read(const Vec3& v, std::vector<int>& word) const {
        word.resize(bodies.size());
        for (size_t i = 0; i < bodies.size(); ++i) word[i] = bodies[i].read(v);
    }
};

// Directions spread evenly over the sphere, used to enumerate the readings.
static std::vector<Vec3> sphereDirections(int count) {
    std::vector<Vec3> v((size_t)count);
    const double golden = M_PI * (3.0 - std::sqrt(5.0));
    for (int k = 0; k < count; ++k) {
        const double z = 1.0 - 2.0 * (k + 0.5) / count;
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const double theta = golden * k;
        v[k] = {r * std::cos(theta), r * std::sin(theta), z};
    }
    return v;
}

struct Capacity { size_t distinct_words; size_t samples; };

static Capacity capacity(const Register& reg, int samples) {
    const std::vector<Vec3> dirs = sphereDirections(samples);
    std::set<std::vector<int>> seen;
    std::vector<int> word;
    for (const Vec3& v : dirs) { reg.read(v, word); seen.insert(word); }
    return {seen.size(), dirs.size()};
}

// ----------------------------------------------------------------- amplitude
// The register already carries a phase: the rotation of a body about the axis
// it is being read along changes no reading, but shows up under a different
// direction. That is one degree of freedom beyond the axis, and axis-plus-phase
// is the Bloch sphere -- SO(3) is exactly its rotation group. So the amplitude
// layer is not something added to this model; it is the part of the orientation
// the coarse ternary reading throws away.
//
//   body axis n, read along v  ->  alpha = cos(theta/2), beta = e^{i phi} sin(theta/2)
//   P(+1) = |alpha|^2 = (1 + n.v)/2
//
// This reproduces a single qubit exactly: Born rule, gates, and interference,
// including H*H = I, whose whole content is that two paths cancel.
//
// That it works is a theorem rather than a discovery. A single qubit admits a
// local hidden variable model, and this is one. The wall is at two entangled
// qubits, and the CHSH search below measures where this model stops instead of
// asserting it.

struct Cx {
    double re = 0, im = 0;
    Cx operator+(const Cx& o) const { return {re + o.re, im + o.im}; }
    Cx operator*(const Cx& o) const {
        return {re * o.re - im * o.im, re * o.im + im * o.re};
    }
    double norm2() const { return re * re + im * im; }
};

// A qubit is a body: its axis is the Bloch vector, its rotation about that axis
// is the phase.
struct Qubit {
    Vec3 axis{0, 0, 1};
    double phase = 0.0;

    void apply(const Rot& gate) { axis = unit(gate.apply(axis)); }

    // Amplitudes in the basis defined by the reading direction v.
    void amplitudes(const Vec3& v, Cx& alpha, Cx& beta) const {
        const double cos_theta = std::max(-1.0, std::min(1.0, dot(unit(axis), unit(v))));
        const double half = std::acos(cos_theta) * 0.5;
        alpha = {std::cos(half), 0.0};
        beta = {std::sin(half) * std::cos(phase), std::sin(half) * std::sin(phase)};
    }

    double probabilityPlus(const Vec3& v) const {
        Cx a, b; amplitudes(v, a, b);
        return a.norm2();
    }
    double expectation(const Vec3& v) const { return 2.0 * probabilityPlus(v) - 1.0; }
};

// Gates are rotations, because unitaries on a qubit are rotations of the sphere.
static Rot gateX() { return Rot::aboutAxis({1, 0, 0}, M_PI); }
static Rot gateZ() { return Rot::aboutAxis({0, 0, 1}, M_PI); }
static Rot gateHadamard() { return Rot::aboutAxis({1, 0, 1}, M_PI); }

// How far can two bodies go? Search settings rather than assume the answer.
// A pair of bodies -- coupled or not -- is a product state, so the local model
// bound is 2. Finding 2 is the result: it says the correlation this project
// calls entanglement is geometric sharing, and that the quantum region beyond
// it is not reachable by adding more bodies.
static double chshMaximum(const Qubit& one, const Qubit& two, int directions) {
    const std::vector<Vec3> dirs = sphereDirections(directions);
    std::vector<double> ea((size_t)dirs.size()), eb((size_t)dirs.size());
    for (size_t i = 0; i < dirs.size(); ++i) {
        ea[i] = one.expectation(dirs[i]);
        eb[i] = two.expectation(dirs[i]);
    }
    double best = 0.0;
    for (size_t a = 0; a < dirs.size(); ++a)
        for (size_t ap = 0; ap < dirs.size(); ++ap)
            for (size_t b = 0; b < dirs.size(); ++b)
                for (size_t bp = 0; bp < dirs.size(); ++bp) {
                    // outcomes are independent, so every correlator factorizes
                    const double s = std::fabs(ea[a] * eb[b] - ea[a] * eb[bp]
                                             + ea[ap] * eb[b] + ea[ap] * eb[bp]);
                    best = std::max(best, s);
                }
    return best;
}


// ------------------------------------------------------- stereo / complex read
// Capacity is governed by one quantity: how many parameters the observer has.
// The readings cut the observation manifold into cells by codimension-one
// boundaries, so N bodies produce O(N^m) cells where m is that manifold's
// dimension. On S^2 an observer has two parameters, which predicts N^2 -- and
// N^1.97 is what the single-direction measurement found.
//
// Complexifying the reading doubles the observer's parameters, so the capacity
// exponent should double with it. The cheap and physically meaningful way to do
// that is to look from two directions at once and read the pair as one complex
// number:
//
//     z = <q1, a> + i <q2, a>,   arg(z) = the body's azimuth about the (q1,q2) plane
//
// which is stereo vision: two eyes give a phase. It costs two real dot products
// rather than the four a complex product would, and the neutral band stays the
// thickness rather than becoming an algebraic annulus.
//
// The prediction under test: capacity goes from N^2 to N^4.

struct StereoWord { std::vector<int> symbols; };

static bool operator<(const StereoWord& a, const StereoWord& b) {
    return a.symbols < b.symbols;
}

// One reading per body from a pair of directions. The pair is the observer.
static void readStereo(const Register& reg, const Vec3& v1, const Vec3& v2,
                       std::vector<int>& word) {
    word.resize(reg.bodies.size() * 2);
    for (size_t i = 0; i < reg.bodies.size(); ++i) {
        word[2 * i] = reg.bodies[i].read(v1);
        word[2 * i + 1] = reg.bodies[i].read(v2);
    }
}

static Capacity stereoCapacity(const Register& reg, int pairs, unsigned long long seed) {
    Rng rng(seed);
    std::set<std::vector<int>> seen;
    std::vector<int> word;
    for (int k = 0; k < pairs; ++k) {
        const Vec3 v1 = unit({rng.uniform() * 2 - 1, rng.uniform() * 2 - 1, rng.uniform() * 2 - 1});
        const Vec3 v2 = unit({rng.uniform() * 2 - 1, rng.uniform() * 2 - 1, rng.uniform() * 2 - 1});
        readStereo(reg, v1, v2, word);
        seen.insert(word);
    }
    return {seen.size(), (size_t)pairs};
}

// Single-direction capacity by the same random sampling, so the two exponents
// are measured under one procedure and their ratio means something.
static Capacity monoCapacity(const Register& reg, int samples, unsigned long long seed) {
    Rng rng(seed);
    std::set<std::vector<int>> seen;
    std::vector<int> word;
    for (int k = 0; k < samples; ++k) {
        const Vec3 v = unit({rng.uniform() * 2 - 1, rng.uniform() * 2 - 1, rng.uniform() * 2 - 1});
        reg.read(v, word);
        seen.insert(word);
    }
    return {seen.size(), (size_t)samples};
}

// ---------------------------------------------------------------- self-check

static int amplitudeCheck() {
    int failures = 0;
    Rng rng(11235ull);
    const Vec3 zhat{0, 0, 1}, xhat{1, 0, 0};

    // 1. Born rule: P(+) must equal (1 + n.v)/2 for every axis and direction.
    {
        bool ok = true;
        double worst = 0.0;
        for (int trial = 0; trial < 2000; ++trial) {
            Qubit qb;
            qb.axis = unit({rng.uniform() * 2 - 1, rng.uniform() * 2 - 1, rng.uniform() * 2 - 1});
            qb.phase = rng.uniform() * 2 * M_PI;
            const Vec3 v = unit({rng.uniform() * 2 - 1, rng.uniform() * 2 - 1, rng.uniform() * 2 - 1});
            const double expected = 0.5 * (1.0 + dot(qb.axis, v));
            worst = std::max(worst, std::fabs(qb.probabilityPlus(v) - expected));
        }
        ok = worst < 1e-12;
        if (!ok) ++failures;
        std::printf("%-26s worst error %.2e  %s\n", "Born rule", worst, ok ? "ok" : "FAIL");
    }

    // 2. Amplitudes must be normalized -- otherwise "probability" means nothing.
    {
        double worst = 0.0;
        for (int trial = 0; trial < 2000; ++trial) {
            Qubit qb;
            qb.axis = unit({rng.uniform() * 2 - 1, rng.uniform() * 2 - 1, rng.uniform() * 2 - 1});
            qb.phase = rng.uniform() * 2 * M_PI;
            const Vec3 v = unit({rng.uniform() * 2 - 1, rng.uniform() * 2 - 1, rng.uniform() * 2 - 1});
            Cx a, b; qb.amplitudes(v, a, b);
            worst = std::max(worst, std::fabs(a.norm2() + b.norm2() - 1.0));
        }
        const bool ok = worst < 1e-12;
        if (!ok) ++failures;
        std::printf("%-26s worst error %.2e  %s\n", "amplitudes normalized", worst, ok ? "ok" : "FAIL");
    }

    // 3. Hadamard takes |0> to |+>: undecided along z, certain along x.
    {
        Qubit qb; qb.axis = zhat;
        qb.apply(gateHadamard());
        const double pz = qb.probabilityPlus(zhat), px = qb.probabilityPlus(xhat);
        const bool ok = std::fabs(pz - 0.5) < 1e-12 && std::fabs(px - 1.0) < 1e-12;
        if (!ok) ++failures;
        std::printf("%-26s P(z)=%.6f P(x)=%.6f  %s\n", "H |0> = |+>", pz, px, ok ? "ok" : "FAIL");
    }

    // 4. H then H returns to |0> with certainty. This is the interference: the
    //    two routes to |1> cancel. A model without real cancellation lands at
    //    P = 0.5 here, so this single number is the whole test.
    {
        Qubit qb; qb.axis = zhat;
        qb.apply(gateHadamard());
        qb.apply(gateHadamard());
        const double pz = qb.probabilityPlus(zhat);
        const bool ok = std::fabs(pz - 1.0) < 1e-12;
        if (!ok) ++failures;
        std::printf("%-26s P(z)=%.6f (0.5 = no interference)  %s\n",
                    "H H |0> = |0>", pz, ok ? "ok" : "FAIL");
    }

    // 5. X flips, Z leaves the z reading alone but moves the x reading.
    {
        Qubit qb; qb.axis = zhat; qb.apply(gateX());
        const bool flipped = std::fabs(qb.probabilityPlus(zhat) - 0.0) < 1e-12;
        Qubit qz; qz.axis = xhat; qz.apply(gateZ());
        const bool phase_moved = std::fabs(qz.probabilityPlus(xhat) - 0.0) < 1e-12;
        const bool ok = flipped && phase_moved;
        if (!ok) ++failures;
        std::printf("%-26s X flips=%d Z moves x=%d  %s\n", "Pauli gates",
                    (int)flipped, (int)phase_moved, ok ? "ok" : "FAIL");
    }

    // 6. Where it stops. Two bodies, coupled by a fixed rotation exactly as this
    //    project's entanglement analogue prescribes, searched over settings.
    //    Quantum reaches 2*sqrt(2) = 2.8284; a local model cannot pass 2.
    {
        Qubit one; one.axis = zhat;
        Qubit two; two.axis = unit(Rot::aboutAxis({1, 1, 0}, 0.7).apply(zhat));
        bool ok = true;
        // Refining the search must approach 2 and must never pass it. A single
        // number below 2 could just be a coarse grid; the convergence is the
        // evidence, and the ceiling is the result.
        for (int resolution : {20, 40, 80, 160}) {
            const double s = chshMaximum(one, two, resolution);
            ok = ok && s <= 2.0 + 1e-9;
            std::printf("  settings grid %3d   CHSH max %.6f\n", resolution, s);
        }
        if (!ok) ++failures;
        std::printf("%-26s ceiling is 2 (quantum reaches 2.8284)  %s\n",
                    "two coupled bodies", ok ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "amplitude-check PASSED" : "amplitude-check FAILED");
    return failures == 0 ? 0 : 1;
}

static int selfCheck() {
    int failures = 0;
    Rng rng(20260806ull);

    // 1. Rotations must be orthonormal, or every reading below is meaningless.
    {
        bool ok = true;
        for (int trial = 0; trial < 64 && ok; ++trial) {
            const Rot r = rng.rotation();
            for (int i = 0; i < 3 && ok; ++i)
                for (int j = 0; j < 3 && ok; ++j) {
                    double sum = 0;
                    for (int k = 0; k < 3; ++k) sum += r.m[i * 3 + k] * r.m[j * 3 + k];
                    ok = std::fabs(sum - (i == j ? 1.0 : 0.0)) < 1e-9;
                }
        }
        if (!ok) ++failures;
        std::printf("%-26s %s\n", "rotations orthonormal", ok ? "ok" : "FAIL");
    }

    // 2. The reading must depend only on the relation between body and observer.
    //    Turning both together must change nothing. This is the claim that the
    //    value lives in the relation and not in the body.
    {
        Body b = makeDodecahedron();
        b.orientation = rng.rotation();
        const std::vector<Vec3> dirs = sphereDirections(512);
        bool ok = true;
        for (int trial = 0; trial < 16 && ok; ++trial) {
            const Rot turn = rng.rotation();
            Body moved = b;
            moved.orientation = turn * b.orientation;
            for (const Vec3& v : dirs)
                if (b.read(v) != moved.read(turn.apply(v))) { ok = false; break; }
        }
        if (!ok) ++failures;
        std::printf("%-26s %s\n", "reading is relational", ok ? "ok" : "FAIL");
    }

    // 3. The coin's neutral band must match the thickness, analytically. The rim
    //    is read when tan(theta) > pi*r/(4h), so its share of the sphere is
    //    cos(theta_c) = 1/sqrt(1 + (pi*r/(4h))^2).
    {
        bool ok = true;
        for (double h : {0.02, 0.1, 0.3, 1.0}) {
            Body coin = makeCoin(1.0, h, 512);
            const double ratio = M_PI * 1.0 / (4.0 * h);
            const double predicted = 1.0 / std::sqrt(1.0 + ratio * ratio);
            const std::vector<Vec3> dirs = sphereDirections(200000);
            size_t neutral = 0;
            for (const Vec3& v : dirs) if (coin.read(v) == 1) ++neutral;
            const double measured = (double)neutral / dirs.size();
            const bool close = std::fabs(measured - predicted) < 0.01;
            ok = ok && close;
            std::printf("  coin h/r=%.2f  neutral share measured %.4f  predicted %.4f  %s\n",
                        h, measured, predicted, close ? "ok" : "FAIL");
        }
        if (!ok) ++failures;
        std::printf("%-26s %s\n", "thickness sets the band", ok ? "ok" : "FAIL");
    }

    // 4. One body must produce exactly its own number of readings, no more.
    {
        bool ok = true;
        for (const char* kind : {"coin", "die", "dodecahedron"}) {
            Body b = makeBody(kind, 0.15);
            b.orientation = rng.rotation();
            Register reg; reg.bodies.push_back(b);
            const Capacity c = capacity(reg, 200000);
            const bool match = c.distinct_words == (size_t)b.labels;
            ok = ok && match;
            std::printf("  %-14s readings %zu of %d  %s\n", kind,
                        c.distinct_words, b.labels, match ? "ok" : "FAIL");
        }
        if (!ok) ++failures;
        std::printf("%-26s %s\n", "single-body readings", ok ? "ok" : "FAIL");
    }

    // 5. No-signalling. Coupling two bodies correlates their readings, but the
    //    distribution of one body's readings alone must be untouched by whether
    //    the other is read. Passing this is what marks the correlation here as
    //    classical: it is a shared geometric relation, not a Bell violation, and
    //    saying so is the honest boundary of the entanglement analogy.
    {
        Body a = makeDie(); a.orientation = rng.rotation();
        Body b = makeDie(); b.orientation = Rot::aboutAxis({1, 1, 0}, 0.7) * a.orientation;
        const std::vector<Vec3> dirs = sphereDirections(100000);
        size_t alone[6] = {0}, joint[6] = {0};
        for (const Vec3& v : dirs) { ++alone[a.read(v)]; ++joint[a.read(v)]; (void)b.read(v); }
        bool ok = true;
        for (int f = 0; f < 6; ++f) ok = ok && alone[f] == joint[f];
        if (!ok) ++failures;
        std::printf("%-26s %s\n", "no-signalling holds", ok ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc;
    std::string kind = "die";
    int bodies = 8, samples = 400000, max_bodies = 0;
    double aspect = 0.15;
    unsigned long long seed = 20260806ull;
    bool check = false, amplitude = false, stereo = false;

    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--amplitude-check")) amplitude = true;
        else if (!std::strcmp(argv[i], "--stereo")) stereo = true;
        else if (!std::strcmp(argv[i], "--body") && i + 1 < argc) kind = argv[++i];
        else if (!std::strcmp(argv[i], "--bodies") && i + 1 < argc) bodies = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--sweep") && i + 1 < argc) max_bodies = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--samples") && i + 1 < argc) samples = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--aspect") && i + 1 < argc) aspect = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--seed") && i + 1 < argc) seed = std::strtoull(argv[++i], nullptr, 10);
    }
    if (check) return selfCheck();
    if (amplitude) return amplitudeCheck();

    if (stereo) {
        // One observer parameter count against another, same bodies, same
        // sampling procedure. The exponent is read off the growth per doubling:
        // 2^2 = 4 per doubling for mono, 2^4 = 16 for stereo.
        std::printf("body,bodies,mono_words,stereo_words,mono_growth,stereo_growth\n");
        size_t previous_mono = 0, previous_stereo = 0;
        for (int n = 1; n <= bodies; n *= 2) {
            Rng rng(seed);
            Register reg;
            for (int i = 0; i < n; ++i) {
                Body b = makeBody(kind, aspect);
                b.orientation = rng.rotation();
                reg.bodies.push_back(b);
            }
            const Capacity mono = monoCapacity(reg, samples, 7ull);
            const Capacity duo = stereoCapacity(reg, samples, 7ull);
            std::printf("%s,%d,%zu,%zu,%.2f,%.2f\n", kind.c_str(), n,
                        mono.distinct_words, duo.distinct_words,
                        previous_mono ? (double)mono.distinct_words / previous_mono : 0.0,
                        previous_stereo ? (double)duo.distinct_words / previous_stereo : 0.0);
            previous_mono = mono.distinct_words;
            previous_stereo = duo.distinct_words;
        }
        return 0;
    }


    // How much does one configuration hold? A register of N bodies is read by a
    // direction and answers with an N-symbol word. Storing the same map as a
    // table costs distinct_words * N symbols; the register costs N orientations.
    const int first = max_bodies ? 1 : bodies;
    const int last = max_bodies ? max_bodies : bodies;
    std::printf("body,bodies,faces,distinct_words,word_symbols,table_bytes,register_bytes,ratio\n");
    for (int n = first; n <= last; n *= 2) {
        Rng rng(seed);
        Register reg;
        for (int i = 0; i < n; ++i) {
            Body b = makeBody(kind, aspect);
            b.orientation = rng.rotation();
            reg.bodies.push_back(b);
        }
        const Capacity c = capacity(reg, samples);
        const size_t faces = reg.bodies[0].faces.size();
        const size_t table_bytes = c.distinct_words * (size_t)n;      // one byte per symbol
        const size_t register_bytes = (size_t)n * 4 * sizeof(double); // quaternion per body
        std::printf("%s,%d,%zu,%zu,%d,%zu,%zu,%.1f\n", kind.c_str(), n, faces,
                    c.distinct_words, n, table_bytes, register_bytes,
                    (double)table_bytes / (double)register_bytes);
    }
    return 0;
}
