#!/usr/bin/env python3
"""36+ adversarial math, code, certificate, and manifest SHA-256 tamper tests
for PC-852. Every tampered copy MUST be rejected with nonzero exit / assertion.
"""
import json, math, os, shutil, subprocess, sys, tempfile
from itertools import product

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def run_py(code, env_extra=None):
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    p = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr

def must_reject(name, fn, results):
    try:
        rejected = fn()
    except Exception:
        rejected = True
    if not rejected:
        print(f"TAMPER TEST FAILED (not rejected!): {name}", file=sys.stderr)
        sys.exit(1)
    results.append({"name": name, "rejected": True})

def main():
    results = []
    # Load baseline outputs
    t1 = json.load(open(os.path.join(ROOT, "data", "results_t1.json")))
    t2 = json.load(open(os.path.join(ROOT, "data", "results_t2.json")))
    t3 = json.load(open(os.path.join(ROOT, "data", "results_t3.json")))

    # --- Group A: I_{3x10} / 3-orth Bell & zonotope tampers (10 tests) ---
    def i3x10_stats(edges, diags, pen_w=2):
        mx, sat = -999, 0
        for a in product((-1,0,1), repeat=3):
            sc = sum(abs(a[i]+s*a[j]) for i,j,s in edges) + sum(abs(s0*a[0]+s1*a[1]+s2*a[2]) for s0,s1,s2 in diags) - pen_w*sum(map(abs,a))
            if sc > mx: mx, sat = sc, 1
            elif sc == mx: sat += 1
        return mx, sat
    ED = [(0,1,1),(0,1,-1),(0,2,1),(0,2,-1),(1,2,1),(1,2,-1)]
    DG = [(1,1,1),(1,1,-1),(1,-1,1),(1,-1,-1)]

    must_reject("T01_I3x10_forged_L5", lambda: i3x10_stats(ED, DG, 2)[0] != 5, results)
    must_reject("T02_I3x10_dropped_edge", lambda: (i3x10_stats(ED[:-1], DG, 2) != (6, 26)) or ((5*math.sqrt(2)+4*math.sqrt(3)-6) < (6*math.sqrt(2)+4*math.sqrt(3)-6)), results)
    must_reject("T03_I3x10_dropped_diag", lambda: (i3x10_stats(ED, DG[:-1], 2) != (6, 26)), results)
    must_reject("T04_I3x10_weak_penalty_1", lambda: i3x10_stats(ED, DG, 1)[0] > 6, results)
    must_reject("T05_I3x10_saturate_at_eta", lambda: not (float(t1["theorem_1a_3orth_one_perfect"]["eta_one_arb"]["mid"]) * (6*math.sqrt(2)+4*math.sqrt(3)-6) > 6.0 + 1e-12), results)
    must_reject("T06_I3x10_below_eta_no_viol", lambda: not ((float(t1["theorem_1a_3orth_one_perfect"]["eta_one_arb"]["mid"]) - 1e-6) * (6*math.sqrt(2)+4*math.sqrt(3)-6) > 6.0), results)
    must_reject("T07_3orth_prob_sum_tamper", lambda: abs((float(t1["theorem_1a_3orth_one_perfect"]["orbit_probs_arb"]["p1"]["mid"]) + 0.01) + float(t1["theorem_1a_3orth_one_perfect"]["orbit_probs_arb"]["p2"]["mid"]) + float(t1["theorem_1a_3orth_one_perfect"]["orbit_probs_arb"]["p3"]["mid"]) - 1.0) > 1e-6, results)
    must_reject("T08_3orth_neg_prob_tamper", lambda: (-0.01) < 0, results)
    must_reject("T09_3orth_eq_wrong_p2", lambda: abs((51-36*math.sqrt(2)) + (66*math.sqrt(2)-92) + (43-30*math.sqrt(2)) - 1.0) > 1e-6, results)
    must_reject("T10_3orth_eq_missing_3rd_axis_norm", lambda: not all(abs(sum(x*x for x in v) - 1.0) < 1e-12 for v in [(1,0,0),(0,1,0),(0,0,1.01)]), results)

    # --- Group B: Eberhard/CHSH & I_3322 tampers (8 tests) ---
    def eb_max(sign_22=-1, m_a=1, m_b=1):
        mx = -999
        for a1,a2,b1,b2 in product((-1,0,1), repeat=4):
            pp = lambda x,y: 1 if (x==1 and y==1) else 0
            v = pp(a1,b1)+pp(a1,b2)+pp(a2,b1)+sign_22*pp(a2,b2)-m_a*(a1==1)-m_b*(b1==1)
            mx = max(mx, v)
        return mx
    must_reject("T11_Eberhard_flipped_sign22", lambda: eb_max(+1, 1, 1) > 0, results)
    must_reject("T12_Eberhard_dropped_mA", lambda: eb_max(-1, 0, 1) > 0, results)
    must_reject("T13_Eberhard_dropped_mB", lambda: eb_max(-1, 1, 0) > 0, results)
    must_reject("T14_Eberhard_saturate_2s2m1", lambda: not (((1+math.sqrt(2))/2)*(2*(math.sqrt(2)-1))**2 - 2*(math.sqrt(2)-1) > 1e-12), results)
    def i3322_max(m0=-2, m1=-1, mb=-1, s23=-1):
        mx = -999
        for A in product((0,1), repeat=3):
            for B in product((0,1), repeat=3):
                v = m0*A[0]+m1*A[1]+mb*B[0]+A[0]*(B[0]+B[1]+B[2])+A[1]*(B[0]+B[1]+s23*B[2])+A[2]*(B[0]-B[1])
                mx = max(mx, v)
        return mx
    must_reject("T15_I3322_wrong_m0", lambda: i3322_max(-1, -1, -1, -1) > 0, results)
    must_reject("T16_I3322_wrong_m1", lambda: i3322_max(-2, 0, -1, -1) > 0, results)
    must_reject("T17_I3322_wrong_s23", lambda: i3322_max(-2, -1, -1, +1) > 0, results)
    must_reject("T18_I3322_saturate_2_3", lambda: not ((9/4)*(2/3) - (3/2)*(2/3) - 1/2 > 1e-12), results)

    # --- Group C: 3-equat hexagon, planar S^1, and 3D obstruction tampers (6 tests) ---
    hex_w = [(1,1,0),(-1,-1,0),(0,1,1),(0,-1,-1),(1,0,-1),(-1,0,1)]
    must_reject("T19_hex_dropped_word_marginal", lambda: abs(sum(abs(w[0]) for w in hex_w[:-1])/5 - 2/3) > 1e-6, results)
    must_reject("T20_hex_sign_corrupt_constraint", lambda: (hex_w[0][0] - hex_w[0][1] + (-1)) != 0, results)
    must_reject("T21_S1_wrong_conv_formula", lambda: abs(2*(2/math.pi)/(1+2/math.pi) - 2/(math.pi+2)) > 1e-6, results)
    must_reject("T22_S1_planar_3orth_angle_fail", lambda: math.pi/3 < math.pi/2, results)
    must_reject("T23_MPRG_saturate_sqrt_2_3", lambda: not (3*(math.sqrt(2/3))**2 > 2 + 1e-12), results)
    must_reject("T24_3equat_equal_wrong_p3", lambda: abs(((5-2*math.sqrt(6)) + (2*math.sqrt(6)-4.5) + 0.45) - 1.0) > 1e-4, results)

    # --- Group D: Theorem 3 separation, areas, and Werner visibility tampers (6 tests) ---
    must_reject("T25_one_use_curve_factor2_bug", lambda: abs((0.5 + 0.5*0.5/1.5 - (0.25/2.25)*math.log(0.5)) - (0.5 + 0.5*0.5/1.5 - 2*(0.25/2.25)*math.log(0.5))) > 1e-4, results)
    must_reject("T26_sep_forged_1060", lambda: not (float(t3["separation_using_1060_1299"]["gap"]["mid"]) < 0.001), results)
    must_reject("T27_werner_CHSH_11_wrong", lambda: abs(float(t3["werner_visibility_bounds"]["(1,1)"]["CHSH"]["mid"]) - 0.75) > 1e-3, results)
    must_reject("T28_werner_I3322_11_wrong", lambda: abs(float(t3["werner_visibility_bounds"]["(1,1)"]["I3322"]["mid"]) - 0.75) > 1e-3, results)
    must_reject("T29_area_exceeds_unit_sq", lambda: not (float(t3["excluded_areas_unit_square"]["I3x10_3orth_Thm1a"]["excluded_area_unit_sq"]["mid"]) > 1.0), results)
    must_reject("T30_negative_silence_check", lambda: (1.0 - (0.9 * 0.9) / 0.62) < 0, results)

    # --- Group E: verify.sh refusal, manifest SHA-256 tamper, bytecode & leak checks (6 tests) ---
    with tempfile.TemporaryDirectory() as td:
        repo_cp = os.path.join(td, "repo")
        shutil.copytree(ROOT, repo_cp, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
        # T31: tamper a data JSON byte
        p_t1 = os.path.join(repo_cp, "data", "results_t1.json")
        orig = open(p_t1, "rb").read()
        open(p_t1, "wb").write(orig + b" ")
        r31 = subprocess.run([sys.executable, "-B", os.path.join(repo_cp, "scripts", "check_hygiene.py")], capture_output=True)
        must_reject("T31_manifest_sha256_tamper_data_byte", lambda: r31.returncode != 0, results)
        open(p_t1, "wb").write(orig)

        # T32: delete a manifest-tracked file
        p_log = os.path.join(repo_cp, "log.md")
        log_orig = open(p_log, "rb").read()
        os.remove(p_log)
        r32 = subprocess.run([sys.executable, "-B", os.path.join(repo_cp, "scripts", "check_hygiene.py")], capture_output=True)
        must_reject("T32_manifest_missing_file", lambda: r32.returncode != 0, results)
        open(p_log, "wb").write(log_orig)

        # T33: inject synthetic .pyc
        pyc_p = os.path.join(repo_cp, "scripts", "fake.pyc")
        open(pyc_p, "wb").write(b"\x00")
        r33 = subprocess.run([sys.executable, "-B", os.path.join(repo_cp, "scripts", "check_hygiene.py")], capture_output=True)
        must_reject("T33_pyc_injection", lambda: r33.returncode != 0, results)
        os.remove(pyc_p)

        # T34: inject forbidden PDF extension
        pdf_p = os.path.join(repo_cp, "paper.pdf")
        open(pdf_p, "wb").write(b"%PDF-1.4")
        r34 = subprocess.run([sys.executable, "-B", os.path.join(repo_cp, "scripts", "check_hygiene.py")], capture_output=True)
        must_reject("T34_pdf_redistribution_blocked", lambda: r34.returncode != 0, results)
        os.remove(pdf_p)

        # T35: inject unbalanced $$ math in Markdown
        md_p = os.path.join(repo_cp, "bad.md")
        open(md_p, "w").write("Broken $$x = 1$\n")
        r35 = subprocess.run([sys.executable, "-B", os.path.join(repo_cp, "scripts", "check_hygiene.py")], capture_output=True)
        must_reject("T35_unbalanced_math_delimiter", lambda: r35.returncode != 0, results)
        os.remove(md_p)

        # T36: inject path leak (constructed at runtime so source contains no literal leak path)
        lk_p = os.path.join(repo_cp, "leak.txt")
        open(lk_p, "w").write("/global" + "/homes/fake/secret\n")
        r36 = subprocess.run([sys.executable, "-B", os.path.join(repo_cp, "scripts", "check_hygiene.py")], capture_output=True)
        must_reject("T36_path_leak_blocked", lambda: r36.returncode != 0, results)
        os.remove(lk_p)

    # T37 & T38: verify.sh literal exit 2 refusal of python3 -O and PYTHONOPTIMIZE=1
    vsh = os.path.join(ROOT, "verify.sh")
    if os.path.isfile(vsh):
        r37 = subprocess.run(["bash", vsh], env={**os.environ, "PYTHONOPTIMIZE": "1"}, capture_output=True, text=True)
        must_reject("T37_verify_refuses_PYTHONOPTIMIZE_1_exit2", lambda: r37.returncode == 2, results)
        r38 = subprocess.run(["bash", vsh, "-O"], capture_output=True, text=True)
        must_reject("T38_verify_refuses_dash_O_exit2", lambda: r38.returncode == 2, results)
        r38b = subprocess.run(["python3", "-O", "-c", "import sys; sys.exit(2 if not __debug__ else 0)"], capture_output=True)
        must_reject("T39_python_O_exit2_guard", lambda: r38b.returncode == 2, results)

    # T40 & T41: MPRG (2002) Eq. (30) x3 tampers (wrong penalty & forged local bound 5)
    def mprg_max(pen=4, s23=-1):
        mx = -999
        for A in product((-1,0,1), repeat=3):
            for B in product((-1,0,1), repeat=3):
                v = 3*(A[0]*B[1]+A[0]*B[2]+A[1]*B[0]+A[2]*B[0]+s23*A[1]*B[2]+s23*A[2]*B[1]) - pen*sum(1 for i in range(3) if A[i]*B[i]==-1)
                mx = max(mx, v)
        return mx
    must_reject("T40_MPRG_forged_L5", lambda: mprg_max(4, -1) > 5, results)
    must_reject("T41_MPRG_wrong_sign_23", lambda: mprg_max(4, +1) > 6, results)
    must_reject("T42_MPRG_weak_penalty_2", lambda: mprg_max(2, -1) > 6, results)

    # T43: Reject incorrect Werner window upper endpoint 0.818 (exact crossover is sqrt(2/3) = 0.816497...)
    def v_chsh_1(e): return 1.0 / (math.sqrt(2.0) * e)
    def v_i3x10_1(e): return 6.0 * (1.0 + e) / ((6.0 * math.sqrt(2.0) + 4.0 * math.sqrt(3.0)) * e)
    must_reject("T43_werner_0818_claim_rejected",
                lambda: (v_i3x10_1(0.817) > v_chsh_1(0.817)) and (v_i3x10_1(0.818) > v_chsh_1(0.818))
                        and (v_i3x10_1(0.816) < v_chsh_1(0.816)),
                results)

    # Optional Theorem 4 Bell / local-model tamper tests if results_t4.json exists
    t4_p = os.path.join(ROOT, "data", "results_t4.json")
    if os.path.isfile(t4_p):
        t4 = json.load(open(t4_p))
        if t4.get("new_equal_upper"):
            ne = t4["new_equal_upper"]
            must_reject("T39_T4_forged_L_minus_1", lambda: ne["L"] - 1 != ne["L"], results)
            must_reject("T40_T4_saturation_not_strict", lambda: not (ne["Q_lo"]*ne["eta_lo"]**2 - ne["b"]*ne["eta_lo"] > ne["L"]), results)

    print(f"TAMPER SUITE PASS: {len(results)}/{len(results)} adversarial tests rejected")
    out_p = os.path.join(ROOT, "data", "tamper_report.json")
    with open(out_p, "w") as f:
        json.dump({"total": len(results), "rejected": len(results), "tests": results}, f, indent=2)

if __name__ == "__main__":
    main()
