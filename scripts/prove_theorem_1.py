#!/usr/bin/env python3
"""Theorem 1 — Exact critical detection efficiencies for 3 orthogonal Alice axes
{e_x, e_y, e_z} against all projective Bob directions y in S^2.

Scope & prior-art credit (#653 / PCR-653, Yi Tang):
  (1a) One perfect detector (REPRODUCTION credited to #653, paper/seven.tex,
       "The short one-perfect upper bound", and matching Zambrini Cruzeiro
       arXiv:2611.37926 Eq. (70)):
       eta_one*(3-orth, S^2) = 6 / (6*sqrt(2) + 4*sqrt(3) - 6)
                             = (-21 + 3*sqrt(2) + 10*sqrt(3) + 12*sqrt{6}) / 47
                             = 0.6373835250256637...
       Note: I_{3x10} <= 6 is literally #653's 3-coordinate-axis, 10-Bob-axis
       inequality multiplied by 6 (all 27 Alice ternary words checked; 26
       nonzero saturate 6), and restricting #653's 7-axis local model to the
       3 coordinate axes already attains the lower bound. Here we independently
       reproduce and certify it via the explicit 3-orbit O_h zonotope
       Z = p1*Z1 + p2*Z2 + p3*Z3 across all 4 face-normal orbits.

  (1b) Two equal detectors (exact value 2/(1+sqrt(2)) was already exact in
       #653 for two orthogonal Alice axes; the NEW part here is the explicit
       local model covering the THIRD orthogonal Alice axis over all y in S^2):
       eta_equal*(3-orth, S^2) = 2*(sqrt(2) - 1) = 2 / (1 + sqrt(2))
                               = 0.8284271247461901...
       Upper bound: 2-axis Eberhard/CHSH lossy inequality on {e_x, e_y}
                    (all 81 ternary assignments checked, exact local max 0).
       Lower bound: exact O_h-symmetric 3-orbit distribution
                    p0 = 0, p1 = 51 - 36*sqrt(2), p2 = 66*sqrt(2) - 93, p3 = 43 - 30*sqrt(2),
                    certified on ALL 13 vertices of the 6-plane circumscribing
                    polytope in the O_h fundamental chamber y1 >= y2 >= y3 >= 0
                    (certificates/cert_3orth_equal.json; 7/7 exact symbolic moment
                    equalities === 0 and every nonzero entry/slack > 6e-4).
"""
import json, math, os
from itertools import product
import sympy as sp
import mpmath as mp
import flint

mp.mp.dps = 80
flint.ctx.dps = 80

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "results_t1.json")

def arb_to_mpf(x):
    return mp.mpf(x.str(75, radius=False))

def arb_interval_str(x, digits=25):
    return {"mid": mp.nstr(arb_to_mpf(x.mid()), digits),
            "lo": f"{float(arb_to_mpf(x.lower())):.16g}",
            "hi": f"{float(arb_to_mpf(x.upper())):.16g}",
            "rad": float(x.rad())}

def verify_1a():
    s2, s3, s6 = sp.sqrt(2), sp.sqrt(3), sp.sqrt(6)
    eta_expr = sp.Rational(6) / (6*s2 + 4*s3 - 6)
    eta_rat = sp.Rational(-21, 47) + sp.Rational(3, 47)*s2 + sp.Rational(10, 47)*s3 + sp.Rational(12, 47)*s6
    assert sp.simplify(eta_expr - eta_rat) == 0

    edges = [(0,1,1),(0,1,-1),(0,2,1),(0,2,-1),(1,2,1),(1,2,-1)]
    diags = [(1,1,1),(1,1,-1),(1,-1,1),(1,-1,-1)]
    all_words = list(product((-1, 0, 1), repeat=3))
    assert len(all_words) == 27
    scores, saturating = [], 0
    for a in all_words:
        sc = (sum(abs(a[i] + s*a[j]) for i, j, s in edges)
              + sum(abs(s0*a[0] + s1*a[1] + s2_*a[2]) for s0, s1, s2_ in diags)
              - 2 * sum(map(abs, a)))
        scores.append(sc)
        if sc == 6:
            saturating += 1
    assert max(scores) == 6 and saturating == 26 and scores[all_words.index((0,0,0))] == 0

    Q_one = 6*s2 + 4*s3 - 6
    assert sp.simplify(Q_one * eta_expr - 6) == 0

    p1 = (123 + 63*s2 - 72*s3 - 30*s6) / 47
    p2 = (-42 - 135*s2 + 114*s3 + 24*s6) / 47
    p3 = (-34 + 72*s2 - 42*s3 + 6*s6) / 47
    assert sp.simplify(p1 + p2 + p3 - 1) == 0
    assert sp.simplify((p1 + 2*p2 + 3*p3)/3 - eta_expr) == 0

    a_s2, a_s3, a_s6 = flint.arb(2).sqrt(), flint.arb(3).sqrt(), flint.arb(6).sqrt()
    ap1 = (123 + 63*a_s2 - 72*a_s3 - 30*a_s6) / 47
    ap2 = (-42 - 135*a_s2 + 114*a_s3 + 24*a_s6) / 47
    ap3 = (-34 + 72*a_s2 - 42*a_s3 + 6*a_s6) / 47
    a_eta = flint.arb(6) / (6*a_s2 + 4*a_s3 - 6)
    assert ap1 > 0 and ap2 > 0 and ap3 > 0

    gens = [
        (1,0,0),(0,1,0),(0,0,1),
        (1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1),
        (1,1,1),(1,1,-1),(1,-1,1),(1,-1,-1),
    ]
    normal_orbits = set()
    for i in range(len(gens)):
        for j in range(i+1, len(gens)):
            u, v = gens[i], gens[j]
            n = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
            if n == (0,0,0):
                continue
            key = tuple(sorted(abs(c) for c in n))
            g = math.gcd(*key)
            normal_orbits.add(tuple(c // g for c in key))
    assert normal_orbits == {(0,0,1), (0,1,1), (1,1,1), (1,1,2)}

    orbits_w = {k: [w for w in all_words if sum(map(abs, w)) == k] for k in (1, 2, 3)}
    assert (len(orbits_w[1]), len(orbits_w[2]), len(orbits_w[3])) == (6, 12, 8)
    face_results = {}
    for n in sorted(normal_orbits):
        norm_sq = n[0]**2 + n[1]**2 + n[2]**2
        norm_expr = sp.sqrt(norm_sq)
        s_vals = {k: sp.Rational(sum(abs(w[0]*n[0]+w[1]*n[1]+w[2]*n[2]) for w in orbits_w[k]), len(orbits_w[k]))
                  for k in (1, 2, 3)}
        h_expr = sp.simplify(p1*s_vals[1] + p2*s_vals[2] + p3*s_vals[3])
        diff = sp.simplify(h_expr - eta_expr * norm_expr)
        a_h = (ap1*int(s_vals[1].p)/int(s_vals[1].q)
               + ap2*int(s_vals[2].p)/int(s_vals[2].q)
               + ap3*int(s_vals[3].p)/int(s_vals[3].q))
        a_rhs = a_eta * flint.arb(norm_sq).sqrt()
        if n in {(0,0,1), (0,1,1), (1,1,1)}:
            assert diff == 0
            ratio_s = "1.0"
        else:
            assert a_h - a_rhs > 0
            ratio_s = mp.nstr(arb_to_mpf(a_h / a_rhs), 18)
        face_results[str(n)] = {
            "supp_123": [str(s_vals[1]), str(s_vals[2]), str(s_vals[3])],
            "exact_diff": str(diff),
            "ratio_h_over_eta_norm": ratio_s,
            "tight": (diff == 0),
        }

    return {
        "eta_one_exact": str(eta_rat),
        "eta_one_arb": arb_interval_str(a_eta),
        "bell_I3x10_local_bound": 6,
        "bell_I3x10_saturating_words": saturating,
        "bell_I3x10_total_words": len(all_words),
        "bell_I3x10_quantum_coeff": str(Q_one),
        "orbit_probs_symbolic": {"p1": str(sp.simplify(p1)), "p2": str(sp.simplify(p2)), "p3": str(sp.simplify(p3))},
        "orbit_probs_arb": {"p1": arb_interval_str(ap1), "p2": arb_interval_str(ap2), "p3": arb_interval_str(ap3)},
        "zonotope_face_orbits": face_results,
        "compare_pcr653_seven_tex": "6/(6*sqrt(2)+4*sqrt(3)-6)",
        "pcr653_reproduction_exact_diff": str(sp.simplify(eta_expr - sp.Rational(6)/(6*s2+4*s3-6))),
        "prior_art_status": "REPRODUCTION_CREDITED_TO_PCR653_SEVEN_TEX_AND_2611_37926",
        "all_y_proof_status": "EXACT_ALL_S2_ZERO_GAP",
    }

def verify_1b():
    s2 = sp.sqrt(2)
    eta_eq = 2*(s2 - 1)
    assert sp.simplify(eta_eq - sp.Rational(2)/(1 + s2)) == 0
    a_sqrt2 = flint.arb(2).sqrt()
    a_eta = 2*(a_sqrt2 - 1)

    eb_max, eb_sat = -999, 0
    for a1, a2, b1, b2 in product((-1, 0, 1), repeat=4):
        val = ((1 if a1==1 and b1==1 else 0) + (1 if a1==1 and b2==1 else 0)
               + (1 if a2==1 and b1==1 else 0) - (1 if a2==1 and b2==1 else 0)
               - (1 if a1==1 else 0) - (1 if b1==1 else 0))
        if val > eb_max:
            eb_max, eb_sat = val, 1
        elif val == eb_max:
            eb_sat += 1
    assert eb_max == 0

    J_coeff = (3*(1 + 1/s2) - (1 - 1/s2)) / 4
    assert sp.simplify(J_coeff - (1 + s2)/2) == 0
    assert sp.simplify(J_coeff * eta_eq**2 - eta_eq) == 0

    p0 = sp.Integer(0)
    p1 = 51 - 36*s2
    p2 = 66*s2 - 93
    p3 = 43 - 30*s2
    assert sp.simplify(p0 + p1 + p2 + p3 - 1) == 0
    assert sp.simplify((p1 + 2*p2 + 3*p3)/3 - eta_eq) == 0
    ap1, ap2, ap3 = 51 - 36*a_sqrt2, 66*a_sqrt2 - 93, 43 - 30*a_sqrt2
    assert ap1 > 0 and ap2 > 0 and ap3 > 0

    W3 = list(product((-1, 0, 1), repeat=3))
    orbs = {k: [w for w in W3 if sum(map(abs, w)) == k] for k in range(4)}
    fL = {k: sp.Rational(sum(max(0, abs(w[0]+w[1]) + abs(w[0]) + abs(w[1]) - 2) for w in orbs[k]), len(orbs[k])) for k in range(4)}
    fR = {k: sp.Rational(sum(max(0, abs(w[0]+w[1]) - abs(w[0]) + abs(w[1])) for w in orbs[k]), len(orbs[k])) for k in range(4)}
    lhsL = sp.simplify(p1*fL[1] + p2*fL[2] + p3*fL[3])
    rhsL = sp.simplify(eta_eq**2 * (2 + s2) - 2*eta_eq)
    lhsR = sp.simplify(p1*fR[1] + p2*fR[2] + p3*fR[3])
    rhsR = sp.simplify(eta_eq**2 * s2)
    assert sp.simplify(lhsL - rhsL) == 0 and sp.simplify(lhsR - rhsR) == 0

    # Exact 6-plane outer polytope certificate covering ALL y in S^2 (zero grid gap!)
    cert_path = os.path.join(ROOT, "certificates", "cert_3orth_equal.json")
    cert = json.load(open(cert_path))
    normals_int = cert["normals_int"]
    planes_sp = [(sp.Integer(a)/sp.sqrt(a*a+b*b+c*c), sp.Integer(b)/sp.sqrt(a*a+b*b+c*c),
                  sp.Integer(c)/sp.sqrt(a*a+b*b+c*c), sp.Integer(1)) for a,b,c in normals_int]
    planes_sp.extend([(sp.Integer(0),sp.Integer(0),sp.Integer(-1),sp.Integer(0)),
                      (sp.Integer(0),sp.Integer(-1),sp.Integer(1),sp.Integer(0)),
                      (sp.Integer(-1),sp.Integer(1),sp.Integer(0),sp.Integer(0))])
    k_of_w = [sum(map(abs, w)) for w in W3]
    mult_w = {0:1, 1:6, 2:12, 3:8}
    p_map_w = [sp.Integer(0), p1, p2, p3]
    p_w = [p_map_w[k_of_w[m]] / mult_w[k_of_w[m]] for m in range(27)]
    min_global_slack = 1e9
    verified_verts = 0
    for vc in cert["vertices"]:
        i0, j0, k0 = vc["planes_ijk"]
        A_p = sp.Matrix([[planes_sp[i0][0],planes_sp[i0][1],planes_sp[i0][2]],
                         [planes_sp[j0][0],planes_sp[j0][1],planes_sp[j0][2]],
                         [planes_sp[k0][0],planes_sp[k0][1],planes_sp[k0][2]]])
        pt_s = list(A_p.LUsolve(sp.Matrix([planes_sp[i0][3],planes_sp[j0][3],planes_sp[k0][3]])))
        for pl in planes_sp:
            lhs = sp.simplify(pl[0]*pt_s[0] + pl[1]*pt_s[1] + pl[2]*pt_s[2] - pl[3])
            assert float(sp.N(lhs, 40)) <= 1e-35
        spec = vc["spec"]
        basis_info = vc["basis"]
        rows_ind = vc["rows_ind"]
        ae_int = [[1]*54]
        for ax in range(3):
            ae_int.append([1 if W3[c//2][ax] != 0 else 0 for c in range(54)])
            ae_int.append([(W3[c//2][ax] if c%2==0 else -W3[c//2][ax]) for c in range(54)])
        b_single = {info[1] for info in basis_info if info[0] == "single"}
        b_pair = {info[1] for info in basis_info if info[0] == "pair"}
        r_vals = [sp.Integer(0)] * 54
        for m in range(27):
            for s in (0, 1):
                c = 2*m + s; tk = spec[c]
                if tk in ("BASIC", "BASIC_PAIR") or tk == "0": continue
                elif tk == f"p[{m}]": r_vals[c] = p_w[m]
                elif tk.startswith(f"p[{m}]-r["):
                    if m in b_pair: continue
                    ref = int(tk.split("[")[2].rstrip("]"))
                    r_vals[c] = p_w[m] - r_vals[ref]
                else:
                    num, den = tk.split("/")
                    r_vals[c] = sp.Rational(int(num), int(den))
        rhs_sp = [eta_eq]
        for ax in range(3): rhs_sp.extend([eta_eq**2, eta_eq**2 * pt_s[ax]])
        rhs_vec = list(rhs_sp)
        for m in range(27):
            if m in b_pair:
                for row in range(7): rhs_vec[row] -= ae_int[row][2*m+1] * p_w[m]
            else:
                for c in (2*m, 2*m+1):
                    if c not in b_single:
                        for row in range(7):
                            if ae_int[row][c] != 0: rhs_vec[row] -= ae_int[row][c] * r_vals[c]
        B_cols = [([ae_int[row][idx_b] for row in rows_ind] if kind == "single"
                   else [ae_int[row][2*idx_b] - ae_int[row][2*idx_b+1] for row in rows_ind])
                  for kind, idx_b in basis_info]
        A_sp = sp.Matrix([[B_cols[j][ri] for j in range(len(basis_info))] for ri in range(len(rows_ind))])
        sol = A_sp.LUsolve(sp.Matrix([rhs_vec[row] for row in rows_ind]))
        for j, (kind, idx_b) in enumerate(basis_info):
            val = sp.simplify(sol[j])
            if kind == "single": r_vals[idx_b] = val
            else: r_vals[2*idx_b] = val; r_vals[2*idx_b+1] = sp.simplify(p_w[idx_b] - val)
        for row in range(7):
            assert sp.simplify(sum(ae_int[row][c]*r_vals[c] for c in range(54)) - rhs_sp[row]) == 0
        for m in range(27):
            for s in (0, 1):
                v = r_vals[2*m+s]
                if v != 0:
                    fv = float(sp.N(v, 40)); assert fv > 0
                    min_global_slack = min(min_global_slack, fv)
            up = sp.simplify(p_w[m] - r_vals[2*m] - r_vals[2*m+1])
            if up != 0:
                fup = float(sp.N(up, 40)); assert fup > 0
                min_global_slack = min(min_global_slack, fup)
        verified_verts += 1
    assert verified_verts == 13

    # Verify vertex completeness over all C(9,3) = 84 triples in 80-dps flint.arb
    planes_arb = [(flint.arb(a)/flint.arb(a*a+b*b+c*c).sqrt(), flint.arb(b)/flint.arb(a*a+b*b+c*c).sqrt(),
                   flint.arb(c)/flint.arb(a*a+b*b+c*c).sqrt(), flint.arb(1)) for a,b,c in normals_int]
    planes_arb.extend([(flint.arb(0),flint.arb(0),flint.arb(-1),flint.arb(0)),
                       (flint.arb(0),flint.arb(-1),flint.arb(1),flint.arb(0)),
                       (flint.arb(-1),flint.arb(1),flint.arb(0),flint.arb(0))])
    found_ijk, all_pts_arb = set(), []
    for i in range(9):
        for j in range(i+1, 9):
            for k in range(j+1, 9):
                Aa = flint.arb_mat([[planes_arb[i][0],planes_arb[i][1],planes_arb[i][2]],
                                    [planes_arb[j][0],planes_arb[j][1],planes_arb[j][2]],
                                    [planes_arb[k][0],planes_arb[k][1],planes_arb[k][2]]])
                if 0 in Aa.det(): continue
                pt = Aa.solve(flint.arb_mat([[planes_arb[i][3]],[planes_arb[j][3]],[planes_arb[k][3]]]))
                x, y, z = pt[0,0], pt[1,0], pt[2,0]
                if not (x > 0): continue
                if all(pl[0]*x+pl[1]*y+pl[2]*z <= pl[3]+flint.arb("1e-60") for pl in planes_arb):
                    if not any(abs(x-q[0])<1e-20 and abs(y-q[1])<1e-20 and abs(z-q[2])<1e-20 for q in all_pts_arb):
                        all_pts_arb.append((x,y,z)); found_ijk.add((i,j,k))
    cert_ijk = {tuple(vc["planes_ijk"]) for vc in cert["vertices"]}
    assert found_ijk == cert_ijk

    return {
        "eta_equal_exact": "2/(1+sqrt(2))",
        "eta_equal_arb": arb_interval_str(a_eta),
        "eberhard_local_max": eb_max,
        "eberhard_saturating_assignments": eb_sat,
        "eberhard_total_assignments": 81,
        "eberhard_singlet_coeff": str(sp.simplify(J_coeff)),
        "orbit_probs_symbolic": {"p0": "0", "p1": str(p1), "p2": str(p2), "p3": str(p3)},
        "orbit_probs_arb": {"p1": arb_interval_str(ap1), "p2": arb_interval_str(ap2), "p3": arb_interval_str(ap3)},
        "exact_facets_110": {
            "left_f123": [str(fL[k]) for k in (1,2,3)], "left_exact_diff": str(sp.simplify(lhsL - rhsL)),
            "right_f123": [str(fR[k]) for k in (1,2,3)], "right_exact_diff": str(sp.simplify(lhsR - rhsR)),
        },
        "outer_polytope_6plane_vertices_verified": verified_verts,
        "outer_polytope_min_nonzero_slack": min_global_slack,
        "all_y_proof_status": "EXACT_ALL_S2_ZERO_GAP",
    }

def main():
    res = {"theorem_1a_3orth_one_perfect": verify_1a(), "theorem_1b_3orth_equal": verify_1b()}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(res, f, indent=2)
    print("T1 PASS:",
          "eta_one*(3-orth) =", res["theorem_1a_3orth_one_perfect"]["eta_one_arb"]["mid"][:20],
          "eta_eq*(3-orth) =", res["theorem_1b_3orth_equal"]["eta_equal_arb"]["mid"][:20],
          "polytope_verts =", res["theorem_1b_3orth_equal"]["outer_polytope_6plane_vertices_verified"],
          "status =", res["theorem_1b_3orth_equal"]["all_y_proof_status"])

if __name__ == "__main__":
    main()
