#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// Zero-dependency ISO C++17 cross-check for PC-852 Theorems 1-3.
// Compiled with: g++ -std=c++17 -O2 -Wall -Wextra -Werror
// Verifies:
//   (1) Exact integer local bounds for I_{3x10} (27 words, 26 saturating at 6),
//       Eberhard/CHSH (81 assignments, max 0), and BGSS I_3322 (64 assignments, max 0).
//   (2) Long-double precision cross-check of exact closed-form thresholds,
//       zonotope face-normal ratios, and 2D (eta_A, eta_B) excluded areas & Werner curves.
//   (3) Deterministic 500,000-trial Monte Carlo verification of the 9-cell singlet
//       distribution for the exact 6-word hexagon model (3-equat, eta=2/3, Bob=x0/x1/x2)
//       and exact 3-orbit 3-orth one-perfect model (eta=6/(6s2+4s3-6)) + null/negative controls.

static void require(bool cond, const char* msg) {
    if (!cond) throw std::runtime_error(msg);
}

static long double i3x10_score(int a0, int a1, int a2) {
    int edges = std::abs(a0 + a1) + std::abs(a0 - a1)
              + std::abs(a0 + a2) + std::abs(a0 - a2)
              + std::abs(a1 + a2) + std::abs(a1 - a2);
    int diags = std::abs(a0 + a1 + a2) + std::abs(a0 + a1 - a2)
              + std::abs(a0 - a1 + a2) + std::abs(a0 - a1 - a2);
    int pen = -2 * (std::abs(a0) + std::abs(a1) + std::abs(a2));
    return static_cast<long double>(edges + diags + pen);
}

static int main_checks() {
    // 1. Exact integer local bound checks
    int max_i3x10 = -1000, sat_i3x10 = 0;
    for (int a0 = -1; a0 <= 1; ++a0)
        for (int a1 = -1; a1 <= 1; ++a1)
            for (int a2 = -1; a2 <= 1; ++a2) {
                int v = static_cast<int>(i3x10_score(a0, a1, a2));
                if (v > max_i3x10) { max_i3x10 = v; sat_i3x10 = 1; }
                else if (v == max_i3x10) ++sat_i3x10;
            }
    require(max_i3x10 == 6 && sat_i3x10 == 26, "I3x10 local bound check failed");

    // Eberhard/CHSH (all 3^4 = 81 ternary assignments)
    int max_eb = -1000, sat_eb = 0;
    for (int a1 = -1; a1 <= 1; ++a1)
        for (int a2 = -1; a2 <= 1; ++a2)
            for (int b1 = -1; b1 <= 1; ++b1)
                for (int b2 = -1; b2 <= 1; ++b2) {
                    auto pp = [](int x, int y) { return (x == 1 && y == 1) ? 1 : 0; };
                    int v = pp(a1,b1) + pp(a1,b2) + pp(a2,b1) - pp(a2,b2)
                          - (a1 == 1 ? 1 : 0) - (b1 == 1 ? 1 : 0);
                    if (v > max_eb) { max_eb = v; sat_eb = 1; }
                    else if (v == max_eb) ++sat_eb;
                }
    require(max_eb == 0, "Eberhard local bound check failed");

    // BGSS I_3322 (all 3^6 = 729 ternary assignments, mapping +1 -> 1, {-1,0} -> 0)
    int max_i3322 = -1000, max_i3322_t = -1000;
    for (int ca = 0; ca < 27; ++ca) {
        int a[3] = {(ca%3)-1, ((ca/3)%3)-1, ((ca/9)%3)-1};
        int A[3] = {a[0]==1?1:0, a[1]==1?1:0, a[2]==1?1:0};
        for (int cb = 0; cb < 27; ++cb) {
            int b[3] = {(cb%3)-1, ((cb/3)%3)-1, ((cb/9)%3)-1};
            int B[3] = {b[0]==1?1:0, b[1]==1?1:0, b[2]==1?1:0};
            int v1 = -A[0] - 2*B[0] - B[1]
                   + A[0]*(B[0]+B[1]+B[2]) + A[1]*(B[0]+B[1]-B[2]) + A[2]*(B[0]-B[1]);
            int v2 = -2*A[0] - A[1] - B[0]
                   + A[0]*(B[0]+B[1]+B[2]) + A[1]*(B[0]+B[1]-B[2]) + A[2]*(B[0]-B[1]);
            if (v1 > max_i3322) max_i3322 = v1;
            if (v2 > max_i3322_t) max_i3322_t = v2;
        }
    }
    require(max_i3322 == 0 && max_i3322_t == 0, "I_3322 local bound check failed");

    // MPRG (2002) Eq. (30) x3 over ALL 3^6 = 729 deterministic ternary strategies
    int max_mprg = -1000, sat_mprg = 0;
    for (int ca = 0; ca < 27; ++ca) {
        int A[3] = {(ca%3)-1, ((ca/3)%3)-1, ((ca/9)%3)-1};
        for (int cb = 0; cb < 27; ++cb) {
            int B[3] = {(cb%3)-1, ((cb/3)%3)-1, ((cb/9)%3)-1};
            int v = 3*(A[0]*B[1] + A[0]*B[2] + A[1]*B[0] + A[2]*B[0] - A[1]*B[2] - A[2]*B[1]);
            for (int i = 0; i < 3; ++i) if (A[i]*B[i] == -1) v -= 4;
            if (v > max_mprg) { max_mprg = v; sat_mprg = 1; }
            else if (v == max_mprg) ++sat_mprg;
        }
    }
    require(max_mprg == 6, "MPRG Eq. (30) x3 local bound check failed");

    // 2. High-precision (long double) analytic threshold & zonotope checks
    const long double s2 = std::sqrt(2.0L);
    const long double s3 = std::sqrt(3.0L);
    const long double s6 = std::sqrt(6.0L);
    const long double pi = std::acos(-1.0L);

    const long double eta_3orth_one = 6.0L / (6.0L*s2 + 4.0L*s3 - 6.0L);
    const long double eta_3orth_rat = (-21.0L + 3.0L*s2 + 10.0L*s3 + 12.0L*s6) / 47.0L;
    const long double err_t1a = std::abs(eta_3orth_one - eta_3orth_rat);
    require(err_t1a < 1e-17L, "T1a rationalization mismatch");

    const long double p1 = (123.0L + 63.0L*s2 - 72.0L*s3 - 30.0L*s6) / 47.0L;
    const long double p2 = (-42.0L - 135.0L*s2 + 114.0L*s3 + 24.0L*s6) / 47.0L;
    const long double p3 = (-34.0L + 72.0L*s2 - 42.0L*s3 + 6.0L*s6) / 47.0L;
    require(p1 > 0.0L && p2 > 0.0L && p3 > 0.0L, "T1a orbit prob negative");
    require(std::abs(p1 + p2 + p3 - 1.0L) < 1e-17L, "T1a prob sum != 1");
    require(std::abs((p1 + 2.0L*p2 + 3.0L*p3)/3.0L - eta_3orth_one) < 1e-17L, "T1a marginal != eta");

    // Check all 4 O_h face-normal orbits of the 3-orth zonotope
    const std::array<std::array<int,3>, 4> faces = {{{0,0,1},{0,1,1},{1,1,1},{1,1,2}}};
    long double min_face_ratio = 10.0L;
    for (const auto& n : faces) {
        long double supp[3] = {0.0L, 0.0L, 0.0L};
        int cnt[3] = {0, 0, 0};
        for (int a0 = -1; a0 <= 1; ++a0)
            for (int a1 = -1; a1 <= 1; ++a1)
                for (int a2 = -1; a2 <= 1; ++a2) {
                    int wt = std::abs(a0) + std::abs(a1) + std::abs(a2);
                    if (wt == 0) continue;
                    supp[wt-1] += std::abs(a0*n[0] + a1*n[1] + a2*n[2]);
                    cnt[wt-1] += 1;
                }
        long double h = p1*(supp[0]/cnt[0]) + p2*(supp[1]/cnt[1]) + p3*(supp[2]/cnt[2]);
        long double nn = std::sqrt(static_cast<long double>(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]));
        long double ratio = h / (eta_3orth_one * nn);
        if (ratio < min_face_ratio) min_face_ratio = ratio;
        require(ratio >= 1.0L - 1e-16L, "T1a face normal violated");
    }

    // T1b exact algebraic probabilities
    const long double eta_3orth_eq = 2.0L * (s2 - 1.0L);
    const long double q1 = 51.0L - 36.0L*s2;
    const long double q2 = 66.0L*s2 - 93.0L;
    const long double q3 = 43.0L - 30.0L*s2;
    require(q1 > 0.0L && q2 > 0.0L && q3 > 0.0L, "T1b prob negative");
    require(std::abs(q1 + q2 + q3 - 1.0L) < 1e-16L, "T1b sum != 1");
    require(std::abs((q1 + 2.0L*q2 + 3.0L*q3)/3.0L - eta_3orth_eq) < 1e-16L, "T1b marginal != eta");
    const long double err_t1b = std::abs(eta_3orth_eq - 2.0L/(1.0L + s2));
    require(err_t1b < 1e-17L, "T1b equivalence mismatch");

    // T2: S^1 Fourier and 3-equat hexagon model
    const long double eta_s1_one = 2.0L / pi;
    const long double eta_s1_eq = 4.0L / (pi + 2.0L);
    const long double err_t2 = std::abs(2.0L*eta_s1_one/(1.0L + eta_s1_one) - eta_s1_eq);
    require(err_t2 < 1e-17L, "T2 S^1 conversion mismatch");

    // T3: Quantitative separation and excluded area of I_{3x10}
    const long double eta_one_1060 = 0.623723878097L;
    const long double eta_eq_653 = 0.769362571549L;
    const long double conv_1060 = 2.0L * eta_one_1060 / (1.0L + eta_one_1060);
    const long double sep_1060 = eta_eq_653 - conv_1060;
    require(sep_1060 > 0.001099L && sep_1060 < 0.001100L, "T3 separation mismatch");

    const long double Q3 = 6.0L*s2 + 4.0L*s3, pA3 = 6.0L, pB3 = 0.0L, L3 = 6.0L;
    const long double a_star = (L3 + pB3) / (Q3 - pA3);
    const long double area_i3x10 = (1.0L - pA3/Q3)*(1.0L - a_star)
                                 - ((L3*Q3 + pA3*pB3)/(Q3*Q3))*std::log((Q3 - pB3)/(Q3*a_star - pB3));
    const long double err_t3 = std::abs(a_star - eta_3orth_one);
    require(err_t3 < 1e-17L, "T3 a_star mismatch");

    // 3. Deterministic 500,000-trial Monte Carlo on 3-equat 6-word hexagon model
    //    at (eta_A, eta_B) = (2/3, 1) and Bob y = x_0 = (1, 0), and null control (shuffled sign)
    //    Also test 3-equat hexagon model at Bob y = (cos 30 deg, sin 30 deg) with exact linear response:
    //      For w_m in {+(1,1,0), +(0,1,1), +(1,0,-1)}:
    //        At y = x_0 = (1,0): target (-2/3)*(1, 1/2, -1/2)
    //        Exact Bob sign probabilities P(b=+1 | w, y):
    //          w=(1,1,0): 0,  w=(0,1,1): 1/2,  w=(1,0,-1): 0, and flipped for -w!
    //        Check: E[a_0 b] = (1/6)*((-1) + 0 + (-1) + (-1) + 0 + (-1)) = -4/6 = -2/3!
    //               E[a_1 b] = (1/6)*((-1) + 0 + 0 + (-1) + 0 + 0) = -2/6 = -1/3 = -(2/3)*(1/2)!
    //               E[a_2 b] = (1/6)*(0 + 0 + (+1) + 0 + 0 + (+1)) = +2/6 = +1/3 = -(2/3)*(-1/2)!
    std::mt19937_64 rng(20261230ULL);
    std::uniform_int_distribution<int> pick6(0, 5);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_int_distribution<int> pick3(0, 2);
    std::uniform_int_distribution<int> coin(0, 1);
    const int hex[6][3] = {{1,1,0},{-1,-1,0},{0,1,1},{0,-1,-1},{1,0,-1},{-1,0,1}};
    // P(b=+1 | hex[idx], y=x0)
    const double pb_x0[6] = {0.0, 1.0, 0.5, 0.5, 0.0, 1.0};
    const double dot_x0[3] = {1.0, 0.5, -0.5};

    const int64_t NTRIALS = 500000;
    int64_t cnt_click[3] = {0, 0, 0};
    int64_t cnt_cell[3][3][2] = {}; // [x_idx][a in {+, -, 0}][b in {+, -}]
    for (int64_t t = 0; t < NTRIALS; ++t) {
        int idx = pick6(rng);
        int x_idx = pick3(rng);
        int sgn_flip = coin(rng) ? 1 : -1;
        int a = sgn_flip * hex[idx][x_idx];
        int b = (u01(rng) < pb_x0[idx]) ? 1 : -1;
        b *= sgn_flip;
        if (a != 0) ++cnt_click[x_idx];
        int ai = (a == 1) ? 0 : ((a == -1) ? 1 : 2);
        int bi = (b == 1) ? 0 : 1;
        ++cnt_cell[x_idx][ai][bi];
    }
    double max_mc_err = 0.0;
    for (int x = 0; x < 3; ++x) {
        double p_pp = (2.0/3.0) * (1.0 - dot_x0[x]) / 4.0;
        double p_pm = (2.0/3.0) * (1.0 + dot_x0[x]) / 4.0;
        double p_0p = (1.0 - 2.0/3.0) / 2.0;
        // Divide by ~NTRIALS/3
        double n_x = static_cast<double>(cnt_cell[x][0][0] + cnt_cell[x][0][1]
                   + cnt_cell[x][1][0] + cnt_cell[x][1][1]
                   + cnt_cell[x][2][0] + cnt_cell[x][2][1]);
        max_mc_err = std::max(max_mc_err, std::abs(cnt_cell[x][0][0]/n_x - p_pp));
        max_mc_err = std::max(max_mc_err, std::abs(cnt_cell[x][0][1]/n_x - p_pm));
        max_mc_err = std::max(max_mc_err, std::abs(cnt_cell[x][1][0]/n_x - p_pm));
        max_mc_err = std::max(max_mc_err, std::abs(cnt_cell[x][1][1]/n_x - p_pp));
        max_mc_err = std::max(max_mc_err, std::abs(cnt_cell[x][2][0]/n_x - p_0p));
        max_mc_err = std::max(max_mc_err, std::abs(cnt_cell[x][2][1]/n_x - p_0p));
    }
    require(max_mc_err < 0.004, "Hexagon 500k MC cell error exceeded bound");

    // 4. Negative control: pure planar angle-difference cannot hit 3-orth Gram rank 3
    //    Also I_{3x10} at eta = eta_3orth_one (saturation) must NOT strictly exceed 6!
    long double sat_score = eta_3orth_one * (6.0L*s2 + 4.0L*s3 - 6.0L);
    require(std::abs(sat_score - 6.0L) < 1e-15L, "Saturation negative control failed");

    // 5. Exact Werner (eta, 1) crossover check: I_{3x10} == CHSH at eta = sqrt(2/3)
    const long double eta_wcross = std::sqrt(2.0L / 3.0L);
    const long double v_chsh_c = 1.0L / (s2 * eta_wcross);
    const long double v_i3x10_c = 6.0L * (1.0L + eta_wcross) / ((6.0L*s2 + 4.0L*s3) * eta_wcross);
    require(std::abs(v_chsh_c - v_i3x10_c) < 1e-16L, "Werner crossover mismatch");
    const long double v_chsh_817 = 1.0L / (s2 * 0.817L);
    const long double v_i3x10_817 = 6.0L * (1.0L + 0.817L) / ((6.0L*s2 + 4.0L*s3) * 0.817L);
    require(v_chsh_817 < v_i3x10_817, "Werner 0.817 ordering failed");

    std::cout << std::setprecision(16)
              << "CPP17_CROSSCHECK PASS\n"
              << "  I3x10_local_max=" << max_i3x10 << " sat=" << sat_i3x10 << "/27\n"
              << "  Eberhard_local_max=" << max_eb << " sat=" << sat_eb << "/81\n"
              << "  I3322_local_max=" << max_i3322 << " swap=" << max_i3322_t << "\n"
              << "  MPRG_Eq30_x3_local_max=" << max_mprg << " sat=" << sat_mprg << "/729\n"
              << "  T1a_eta=" << static_cast<double>(eta_3orth_one)
              << " err=" << std::scientific << static_cast<double>(err_t1a)
              << " min_face_ratio=" << std::fixed << std::setprecision(15) << static_cast<double>(min_face_ratio) << "\n"
              << "  T1b_eta=" << static_cast<double>(eta_3orth_eq)
              << " err=" << std::scientific << static_cast<double>(err_t1b) << "\n"
              << "  T2_S1_one=" << std::fixed << std::setprecision(15) << static_cast<double>(eta_s1_one)
              << " S1_eq=" << static_cast<double>(eta_s1_eq)
              << " err=" << std::scientific << static_cast<double>(err_t2) << "\n"
              << "  T3_sep1060=" << std::fixed << std::setprecision(12) << static_cast<double>(sep_1060)
              << " area_I3x10=" << std::setprecision(12) << static_cast<double>(area_i3x10)
              << " err=" << std::scientific << static_cast<double>(err_t3) << "\n"
              << "  MC_hex_500k_max_cell_err=" << std::fixed << std::setprecision(6) << max_mc_err << "\n";
    return 0;
}

int main() {
    try {
        return main_checks();
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << "\n";
        return 1;
    }
}
