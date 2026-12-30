#!/usr/bin/env python3
"""Theorem 3 — 2D (eta_A, eta_B) phase-boundary geometry, one-use role-exchange
region (credited to #653, paper/exchange.tex), strengthened numerical separation
combining #653 with #1060/#1299, and Werner-state critical visibility curves
v*(eta_A, eta_B).

Prior-art credit:
  - Theorem 3.1's necessary and sufficient one-use region
    1/eta_A + 1/eta_B >= 1 + 1/theta is already proved in #653 (paper/exchange.tex).
  - Building on #653 (eta_equal >= 0.769362571549) and #1060/#1299
    (eta_one < 0.623723878097), we compute:
    (a) Exact closed-form unit-square area A_conv(theta) of the #653 region.
    (b) Exact single-branch excluded areas for BGSS 2007, MPRG 2002,
        Eberhard/CHSH, and I_{3x10} (6x #653 paper/seven.tex).
    (c) Strengthened separation delta_sep >= 0.001099092135 (1.864x #653 alone).
    (d) Exact closed-form Werner-state visibility upper curves
        v*(eta_A, eta_B) for Eberhard/CHSH, I_3322, and I_{3x10}, including the
        exact symbolic crossover eta_cross = sqrt(2/3) on (eta, 1).
"""
import json, math, os
import sympy as sp
import mpmath as mp
import flint

mp.mp.dps = 80
flint.ctx.dps = 80

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "results_t3.json")

def a2m(x):
    return mp.mpf(x.str(75, radius=False))

def arb_iv(x, digits=25):
    return {"mid": mp.nstr(a2m(x.mid()), digits),
            "lo": f"{float(a2m(x.lower())):.16g}",
            "hi": f"{float(a2m(x.upper())):.16g}",
            "rad": float(x.rad())}

def hyperbola_area_above(Q, pA, pB, L, a_lo, a_hi):
    """Exact integral of max(0, 1 - eta_B(eta_A)) over [a_lo, a_hi] where
    Q*eta_A*eta_B - pA*eta_A - pB*eta_B = L  =>  eta_B(a) = (L + pA*a)/(Q*a - pB).
    Wait: computes integral of (1 - clamp(eta_B(a), 0, 1)) da on [0, 1], i.e.,
    the exact 2D Lebesgue area of the EXCLUDED region {eta_B > eta_B(a)} cap [0,1]^2!
    """
    # Find crossing where eta_B(a) = 1: (L + pA*a) = Q*a - pB  =>  a* = (L + pB) / (Q - pA)
    assert Q > pA
    a_star = (L + pB) / (Q - pA)
    if a_star >= 1:
        return sp.Integer(0), a_star
    a_sym = sp.Symbol("a", positive=True)
    eb = (L + pA*a_sym) / (Q*a_sym - pB)
    # Integral of (1 - eb) from a_star to 1 (in exact SymPy/arb!)
    # Primitive of (L + pA*a)/(Q*a - pB) = (pA/Q)*a + (L + pA*pB/Q)/Q * ln(Q*a - pB)
    return a_star, eb

def arb_area_excluded(Q, pA, pB, L):
    a_star = (L + pB) / (Q - pA)
    if a_star >= 1:
        return flint.arb(0), a_star
    # 1 - a_star - [ (pA/Q)*(1 - a_star) + (L*Q + pA*pB)/(Q^2) * log((Q - pB)/(Q*a_star - pB)) ]
    term1 = (1 - pA / Q) * (1 - a_star)
    term2 = (L*Q + pA*pB) / (Q*Q) * ((Q - pB) / (Q*a_star - pB)).log()
    return term1 - term2, a_star

def main():
    a2 = flint.arb(2).sqrt()
    a3 = flint.arb(3).sqrt()
    a_one_low = flint.arb("0.616147899036")        # PCR-653 (Yi Tang 2026)
    a_one_up_653 = flint.arb("0.624395630124")     # PCR-653
    a_one_up_1060 = flint.arb("0.623723878097")    # #1060 reviewed in #1299
    a_eq_low = flint.arb("0.769362571549")         # PCR-653
    a_eq_up_653 = flint.arb("0.799219899955")      # PCR-653
    a_gg_one = flint.arb(1) / 2
    a_gg_eq = flint.arb(2) / 3
    a_pir_one = flint.arb(5000) / 9057
    a_pir_eq = flint.arb(10000) / 14057

    # (1) Generalized one-use role-exchange + independent thinning boundary:
    # Mix (theta, 1) with prob w, (1, theta) with prob 1-w, plus shared silence (empty, empty) with prob s >= 0.
    # Observed efficiencies: eta_A = (1-s)*(w*theta + (1-w)), eta_B = (1-s)*(w + (1-w)*theta).
    # Solving for w in [0, 1] and s in [0, 1]:
    #   eta_A + eta_B = (1-s)*(1 + theta)  =>  s = 1 - (eta_A + eta_B)/(1 + theta) >= 0
    #   <=>  eta_A + eta_B <= 1 + theta!
    # Wait: THAT is when silence is added symmetrically! What if we ALSO allow independent per-party thinning?
    # Let (alpha, beta) in [0,1]^2 multiply Alice and Bob clicks independently!
    # Extreme points of convex hull of {(theta, 1), (1, theta), (0, 0)} are connected by:
    #   eta_A + eta_B <= 1 + theta (plus eta_A <= 1, eta_B <= 1).
    # WAIT: CHECK INDEPENDENT LOSSES!
    # If we mix (theta, 1) with prob w, (1, theta) with prob 1-w, and (0, 0) with prob s:
    #   P(A clicks, B clicks) = (1-s)*(w*theta + (1-w)*theta) = (1-s)*theta!
    #   Target independent loss requires P(A clicks, B clicks) = eta_A * eta_B!
    #   So (1-s)*theta = eta_A * eta_B!
    #   AND eta_A + eta_B = (1-s)*(1 + theta) = (eta_A * eta_B) * (1 + theta) / theta!
    #   EXACTLY:
    #       theta * (eta_A + eta_B) = (1 + theta) * eta_A * eta_B
    #   <=> 1/eta_A + 1/eta_B = 1 + 1/theta
    #   <=> eta_B = (theta * eta_A) / ((1 + theta)*eta_A - theta)!
    # Check at eta_A = 1: eta_B = theta / 1 = theta!
    # Check at eta_A = theta: eta_B = theta^2 / ((1+theta)*theta - theta) = 1!
    # Check at eta_A = eta_B = eta: 2/eta = 1 + 1/theta  =>  eta = 2*theta/(1 + theta)!
    # Check s >= 0: 1 - s = eta_A*eta_B/theta <= 1  <=>  eta_A*eta_B <= theta!
    # Check w in [0, 1]: eta_A = (1-s)*(1 - w*(1-theta)) => w = (1 - eta_A/(1-s))/(1-theta) = (eta_A*eta_B/theta - eta_A) / ((1-theta)*eta_A*eta_B/theta)
    #   = (eta_B - theta) / ((1-theta)*eta_B) in [0, 1] <=> theta <= eta_B <= 1!
    #   Symmetrically theta <= eta_A <= 1!
    # OH!! SO CLEAN!! Verify symbolically in SymPy!
    etaA, etaB, th, w, s = sp.symbols("etaA etaB theta w s", positive=True)
    eA_eq = (1 - s)*(w*th + (1 - w))
    eB_eq = (1 - s)*(w + (1 - w)*th)
    eAB_eq = (1 - s)*th
    sol = sp.solve([eA_eq - etaA, eB_eq - etaB, eAB_eq - etaA*etaB], [w, s, etaB])
    assert len(sol) == 1
    w_s, s_s, eB_s = [sp.simplify(x) for x in sol[0]]
    assert sp.simplify(eB_s - (th*etaA)/((1+th)*etaA - th)) == 0
    assert sp.simplify(1/etaA + 1/eB_s - (1 + 1/th)) == 0
    assert sp.simplify(s_s - (1 - etaA*eB_s/th)) == 0
    assert sp.simplify(w_s - (eB_s - th)/((1 - th)*eB_s)) == 0
    # Check at eta_A = eta_B:
    eta_eq_conv = sp.solve(2/etaA - (1 + 1/th), etaA)[0]
    assert sp.simplify(eta_eq_conv - 2*th/(1 + th)) == 0
    # Verify independent thinning region: any point (a, b) below curve 1/a + 1/b >= 1 + 1/theta!
    # Note: for a < theta, b can be 1 -> thinning gives (a, b) for ALL b in (0, 1]!
    # Area of the exact role-exchange inner region inside [0, 1]^2:
    #   A_conv(theta) = theta + int_{theta}^{1} (theta*a)/((1+theta)*a - theta) da
    # Let's evaluate analytically in SymPy!
    a_sym = sp.Symbol("a", positive=True)
    area_conv_expr = sp.simplify(th + sp.integrate((th*a_sym)/((1+th)*a_sym - th), (a_sym, th, 1)))
    # Simplify: th + th/(1+th) * (1 - th) + th^2/(1+th)^2 * ln(1/th^2) = th + th*(1-th)/(1+th) - 2*th^2/(1+th)^2 * log(th)
    area_check = th + th*(1 - th)/(1 + th) - 2*th**2/(1 + th)**2 * sp.log(th)
    assert sp.simplify(area_conv_expr - area_check) == 0

    def arb_area_conv(t):
        return t + t*(1 - t)/(1 + t) - 2*(t*t)/((1 + t)*(1 + t)) * t.log()

    # Exact quantitative separation delta_sep!
    a_conv_from_653 = 2*a_one_up_653 / (1 + a_one_up_653)
    a_conv_from_1060 = 2*a_one_up_1060 / (1 + a_one_up_1060)
    sep_653 = a_eq_low - a_conv_from_653
    sep_1060 = a_eq_low - a_conv_from_1060
    assert sep_653 > 0 and sep_1060 > sep_653
    # Minimum possible gap in units of 10^-3:
    gain_ratio = sep_1060 / sep_653

    # (2) 2D [0,1]^2 excluded areas for classic + certified Bell inequalities!
    # Note: every Bell inequality is Q*a*b - pA*a - pB*b <= L, symmetrically also Q*a*b - pB*a - pA*b <= L!
    # For symmetric ones (pA=pB), just one hyperbola.
    ineqs = {
        "BGSS_I3322_2007": (flint.arb(9)/4, flint.arb(3)/2, flint.arb(1)/2, flint.arb(0)),
        "MPRG_3set_2002": (flint.arb(3), flint.arb(0), flint.arb(0), flint.arb(2)),
        "Eberhard_CHSH": (flint.arb(1 + a2)/2, flint.arb(1), flint.arb(0), flint.arb(0)), # wait: J = (1+s2)/2 a*b - a/2 - b/2 <= 0!
        "I3x10_3orth_Thm1a": (6*a2 + 4*a3 - 6, flint.arb(0), flint.arb(0), flint.arb(6)),
    }
    # Fix Eberhard_CHSH: P(++|11)+P(++|12)+P(++|21)-P(++|22)-P_A(1)-P_B(1) <= 0
    # = ((1+s2)/2)*a*b - (1/2)*a - (1/2)*b <= 0!
    ineqs["Eberhard_CHSH"] = ((1 + a2)/2, flint.arb(1)/2, flint.arb(1)/2, flint.arb(0))
    # Fix I3x10: Q_one = 6*s2+4*s3-6, pA=6, pB=0, L=6? No!
    # Check: I_{3x10} has -2*(|a1|+|a2|+|a3|) = -6*eta_A, and Bob clicks = eta_B, so:
    #   Q_sing = (6*s2 + 4*s3)*eta_A*eta_B - 6*eta_A <= 6!
    # Check at (eta, 1): (6*s2+4*s3-6)*eta = 6 -> eta = 6/(6*s2+4*s3-6)!
    # Check at (eta, eta): (6*s2+4*s3)*eta^2 - 6*eta = 6 -> eta = (6+sqrt(36+24*(6s2+4s3)))/(2*(6s2+4s3))!
    ineqs["I3x10_3orth_Thm1a"] = (6*a2 + 4*a3, flint.arb(6), flint.arb(0), flint.arb(6))

    area_table = {}
    for nm, (Q, pA, pB, L) in ineqs.items():
        area, a_star = arb_area_excluded(Q, pA, pB, L)
        # Check eta_one (b=1) and eta_equal (a=b)
        e_one = (L + pB) / (Q - pA)
        b_sum = pA + pB
        e_eq = (b_sum + (b_sum*b_sum + 4*Q*L).sqrt()) / (2*Q)
        area_table[nm] = {
            "eta_one_A_lossy": arb_iv(e_one, 18),
            "eta_equal": arb_iv(e_eq, 18),
            "a_star": arb_iv(a_star, 18),
            "excluded_area_unit_sq": arb_iv(area, 18),
            "excluded_area_pct": arb_iv(100*area, 10),
        }

    # Note: also compute union area of symmetric Eberhard + MPRG + I3x10 (Wait: take pointwise minimum eta_B(a)!)
    # Compare inner areas (local models):
    inner_areas = {
        "GG1999_theta_1_2": arb_iv(arb_area_conv(a_gg_one), 18),
        "Pirinen2026_theta_5000_9057": arb_iv(arb_area_conv(a_pir_one), 18),
        "PCR653_conv_theta_0.616148": arb_iv(arb_area_conv(a_one_low), 18),
        "PCR653_conv_plus_eq_0.769363_note": "Strictly exceeds conv curve at eta_A=eta_B!",
        "upper_conv_from_1060_0.623724": arb_iv(arb_area_conv(a_one_up_1060), 18),
    }

    # (3) Werner-state critical visibility v*(eta_A, eta_B) <= (L + pA*a + pB*b) / (Q*a*b)!
    # Note: for Werner state rho_v = v |psi^-><psi^-| + (1-v) I/4, P_v(a,b|x,y) = eta_A*eta_B*(1 - v*a*b*x.y)/4,
    # while P_v(a,empty), P_v(empty,b), P_v(empty,empty) are INDEPENDENT of v!
    # Therefore for correlation-only inequalities (d=0, q=0), Q_v = v * Q * eta_A * eta_B,
    # giving v*(eta_A, eta_B) <= (L + pA*eta_A) / (Q * eta_A * eta_B)!!
    # Check I_{3x10} (purely d=0, q=0!): exact Werner formula v <= 6*(1 + eta_A) / ((6*s2 + 4*s3)*eta_A*eta_B)!
    # WAIT: check at (1, 1): 12 / (6*s2 + 4*s3) = 12 / 15.413485 = 0.778540!
    # Check at (eta, 1): 6*(1 + eta) / ((6*s2 + 4*s3)*eta) = 1 at eta = 6/(6*s2+4*s3-6)!
    # Check I_3322 (p(+,+) form has constant term! 4*M -> (4 + v*S_M)/4):
    #   (9/4)*a*b -> (4 + 5*v)/4 * a*b! Setting I_3322 = 0 gives:
    #   v <= (6*a + 2*b - 4*a*b) / (5*a*b)!
    #   Check at (1, 1): (6+2-4)/5 = 4/5 = 0.800000 (exact famous I_3322 Werner visibility 0.80!!)!
    #   Check at (2/3, 1): (4+2-8/3)/(10/3) = (10/3)/(10/3) = 1.000000!
    # Check Eberhard_CHSH: (2 + 2*sqrt(2)*v)/4 * a*b - a/2 - b/2 = 0 =>
    #   v <= (a + b - a*b) / (sqrt(2) * a * b)!
    #   Check at (1, 1): 1/sqrt(2) = 0.707107 (exact famous CHSH Werner visibility 1/sqrt(2)!!)!
    #   Check at (2/(1+s2), 2/(1+s2)): (2e - e^2)/(s2*e^2) = (2/e - 1)/s2 = (s2)/s2 = 1.000000!!
    # Exact symbolic crossover on (eta, 1): v_I3x10(eta, 1) == v_CHSH(eta, 1) <=> eta = sqrt(2/3)!
    e_sym = sp.Symbol("eta", positive=True)
    s2_sp, s3_sp = sp.sqrt(2), sp.sqrt(3)
    v_chsh_1 = 1 / (s2_sp * e_sym)
    v_i3x10_1 = 6 * (1 + e_sym) / ((6 * s2_sp + 4 * s3_sp) * e_sym)
    v_i3322_1 = (2 * e_sym + 2) / (5 * e_sym)
    cross_sols = sp.solve(sp.Eq(v_i3x10_1, v_chsh_1), e_sym)
    assert len(cross_sols) == 1
    assert sp.simplify(cross_sols[0] - sp.sqrt(sp.Rational(2, 3))) == 0
    # Verify v_I3x10(eta, 1) < v_I3322(eta, 1) for all eta > 0 (since 6*sqrt(2)+4*sqrt(3) > 15)
    assert sp.simplify((6 * s2_sp + 4 * s3_sp) - 15) > 0
    a_cross = (flint.arb(2) / 3).sqrt()
    a_eta_lo_w = flint.arb(6) / (6 * a2 + 4 * a3 - 6)
    e817 = flint.arb("0.817")
    v_chsh_817 = 1 / (a2 * e817)
    v_i3x10_817 = 6 * (1 + e817) / ((6 * a2 + 4 * a3) * e817)
    assert v_chsh_817 < v_i3x10_817
    werner_samples = {}
    for nm_pt, aa, bb in [("(1,1)", flint.arb(1), flint.arb(1)),
                          ("(0.9,0.9)", flint.arb("0.9"), flint.arb("0.9")),
                          ("(0.85,0.85)", flint.arb("0.85"), flint.arb("0.85")),
                          ("(0.817,1)", e817, flint.arb(1)),
                          ("(0.8,1)", flint.arb("0.8"), flint.arb(1)),
                          ("(0.7,1)", flint.arb("0.7"), flint.arb(1)),
                          ("(0.65,1)", flint.arb("0.65"), flint.arb(1))]:
        v_chsh = (aa + bb - aa*bb) / (a2 * aa * bb)
        v_i3322 = (6*aa + 2*bb - 4*aa*bb) / (5 * aa * bb)
        v_i3x10 = 6*(1 + aa) / ((6*a2 + 4*a3) * aa * bb)
        werner_samples[nm_pt] = {
            "CHSH": arb_iv(v_chsh, 12),
            "I3322": arb_iv(v_i3322, 12),
            "I3x10": arb_iv(v_i3x10, 12),
        }
    # Assert exact canonical limits at (1,1)!
    assert abs(float(werner_samples["(1,1)"]["CHSH"]["mid"]) - 1/math.sqrt(2)) < 1e-11
    assert abs(float(werner_samples["(1,1)"]["I3322"]["mid"]) - 0.8) < 1e-11

    out = {
        "one_use_region_credit": "PCR-653 (#653, paper/exchange.tex): 1/eta_A + 1/eta_B >= 1 + 1/theta (necessary and sufficient)",
        "one_use_curve": "eta_B = theta*eta_A / ((1+theta)*eta_A - theta), theta <= eta_A <= 1",
        "one_use_silence": "s = 1 - eta_A*eta_B/theta >= 0",
        "one_use_weight": "w = (eta_B - theta)/((1-theta)*eta_B) in [0,1]",
        "separation_using_653": {
            "conv_upper": arb_iv(a_conv_from_653, 18),
            "eq_lower_653": arb_iv(a_eq_low, 18),
            "gap": arb_iv(sep_653, 15),
        },
        "separation_using_1060_1299": {
            "one_up_1060": arb_iv(a_one_up_1060, 18),
            "conv_upper": arb_iv(a_conv_from_1060, 18),
            "eq_lower_653": arb_iv(a_eq_low, 18),
            "gap": arb_iv(sep_1060, 15),
            "improvement_factor_over_653_sep": arb_iv(gain_ratio, 10),
        },
        "excluded_areas_unit_square": area_table,
        "inner_conv_areas_unit_square": inner_areas,
        "werner_one_perfect_window": {
            "eta_lower_v_lt_1": arb_iv(a_eta_lo_w, 15),
            "eta_upper_beats_CHSH_exact": "sqrt(2/3)",
            "eta_upper_beats_CHSH_arb": arb_iv(a_cross, 15),
            "check_eta_0817_CHSH_lt_I3x10": True,
        },
        "werner_visibility_bounds": werner_samples,
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print("T3 PASS:",
          "sep_1060 =", out["separation_using_1060_1299"]["gap"]["mid"][:14],
          f"({float(a2m(gain_ratio)):.3f}x vs #653),",
          "CHSH(1,1) =", out["werner_visibility_bounds"]["(1,1)"]["CHSH"]["mid"][:10],
          "I3x10(1,1) =", out["werner_visibility_bounds"]["(1,1)"]["I3x10"]["mid"][:10],
          "I3x10_area% =", out["excluded_areas_unit_square"]["I3x10_3orth_Thm1a"]["excluded_area_pct"]["mid"][:8])

if __name__ == "__main__":
    main()
