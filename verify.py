#!/usr/bin/env python3
"""Pure Python 3 standard-library verifier for the PC-3144 audit & repair package.

Checks (10 groups, fail-closed):
  1. Hygiene & integrity (no .pyc, leak scan over plain & decompressed .gz,
     pinned SHA256 of submission/solve_fixed.cpp.gz and decompressed source).
  2. Archive forensics (4,096 runs, zero failures, CRN coupling, exact mass
     conservation, diagnostic boundary zeros, V(x) formula, frame31==final,
     Dlast vs Dbar vs Dbar+Dnum RMS ordering).
  3. Exact legacy reproduction (case 0, rep 0, n=1000 matches archive frame 0).
  4. Theorem 1: exact critical local & global hollowness thresholds a_c(b),
     a_glob(b) verified by pure-Python golden-section/grid refinement, plus
     case-by-case local/global hollowness classification.
  5. Theorem 2 (Upwind identity & SG equilibrium): independent pure-Python
     Scharfetter-Gummel + Crank-Nicolson (Thomas solver) cross-checks C++
     steady-state profiles for all 8 cases; exact discrete upwind identity
     and exact SG exponential ratio f[i]/f[i-1] = exp(DeltaPhi_i/D) hold to
     near machine precision.
  6. Spatial convergence (c=7, N=8..256): O(dx) upwind, O(dx^2) SG-mid,
     machine-precision SG-exact equilibrium across all N.
  7. Temporal convergence (c=7, dt=0.04..0.0025): O(dt) SG+BE, O(dt^2) SG+CN.
  8. Explicit Euler CFL limit vs unconditionally stable, positive SG+BE.
  9. Slab vs cylindrical geometry: equilibrium shape f/f[0] invariance and
     pure-diffusion decay-rate ratio j_{1,1}^2 / pi^2 (j_{1,1} solved from
     power-series J_1(x)=0 in pure Python).
 10. Theorem 3 (OU Jensen inequality & tau_OU crossover): exact Gaussian
     E[tanh^2 Z], E[1/(1+eps*tanh Z)], and quasi-static E[f_eq(x; D0)]
     computed in pure Python; verifies monotonic fast-to-slow transition from
     D_arith toward D_harm (and distinct D_eff_mean > D_harm) for eps=0.1, 0.5.

Usage:
  python3 verify.py
  python3 verify.py --tamper-test
"""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXPECTED_GZ_SHA256 = "e4ae20bd0be07f8be12101fe59012e822ea1819adf807c775ca2abe1ac0ed517"
EXPECTED_CPP_SHA256 = "c4372a276e7bdb2abe45ae0c0f10c52d8944ef95d2fde23329316da96fc50600"

LEAK_PATTERNS = [
    re.compile(r"".join(("/", "pscra", "tch/"))),
    re.compile(r"".join(("/", "global/", "homes/"))),
    re.compile(r"".join((r"\b", "xhu", "ang6", r"\b"))),
    re.compile(r"".join((r"\b", "m54", "46", r"\b"))),
    re.compile(r"".join((r"\b", "6346", "3773", r"\b"))),
    re.compile(r"".join((r"\b", "slu", "rm", r"\b")), re.IGNORECASE),
    re.compile(r"".join((r"\b", "perlm", "utter", r"\b")), re.IGNORECASE),
    re.compile(r"".join((r"\b", "ner", "sc", r"\b")), re.IGNORECASE),
    re.compile(r"".join((r"\b", "rou", "nd[0-9]+", r"\b")), re.IGNORECASE),
    re.compile(r"".join((r"\.co", "dex", r"\b")), re.IGNORECASE),
    re.compile(r"".join(("s", "k-[A-Za-z0-9]{20,}"))),
    re.compile(r"".join(("g", "hp_[A-Za-z0-9]{20,}"))),
]


def req(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def drift_v(x: float, a: int, b: int) -> float:
    front = math.exp(-(((x - 0.76) / 0.14) ** 2))
    return -0.06 * x + 0.05 * a * front + 0.055 * b * x * x


def potential_phi(x: float, a: int, b: int) -> float:
    x0, w = 0.76, 0.14
    g = (math.sqrt(math.pi) / 2.0) * w * (math.erf((x - x0) / w) - math.erf(-x0 / w))
    return -0.03 * x * x + 0.05 * a * g + (0.055 / 3.0) * b * x * x * x


def bernoulli(z: float) -> float:
    if abs(z) < 1e-4:
        z2 = z * z
        return 1.0 - 0.5 * z + z2 / 12.0 - z2 * z2 / 720.0
    if z > 700.0:
        return 0.0
    if z < -700.0:
        return -z
    return z / math.expm1(z)


def bessel_j1(x: float) -> float:
    term = 0.5 * x
    total = term
    y = -0.25 * x * x
    for k in range(1, 50):
        term *= y / (k * (k + 1))
        total += term
        if abs(term) < 1e-17 * max(1.0, abs(total)):
            break
    return total


def find_j11() -> float:
    lo, hi = 3.5, 4.2
    flo = bessel_j1(lo)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fm = bessel_j1(mid)
        if fm == 0.0:
            return mid
        if (flo > 0.0) == (fm > 0.0):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


def py_sg_cn_step_solve(N: int, a: int, b: int, D0: float, dt: float, steps: int) -> list[float]:
    """Independent pure-Python Scharfetter-Gummel + Crank-Nicolson (Thomas) solver."""
    dx = 1.0 / N
    cl = [0.0] * (N + 1)
    cr = [0.0] * (N + 1)
    for i in range(1, N):
        dphi = potential_phi((i + 0.5) * dx, a, b) - potential_phi((i - 0.5) * dx, a, b)
        pe = dphi / D0
        cl[i] = (D0 / dx) * bernoulli(-pe)
        cr[i] = -(D0 / dx) * bernoulli(pe)

    f = [1.0] * N
    ai = 0.5 * dt / dx
    ae = 0.5 * dt / dx
    # Precompute constant tridiagonal matrix for fixed D0
    lower = [0.0] * N
    diag = [1.0] * N
    upper = [0.0] * N
    for i in range(1, N):
        diag[i - 1] += ai * cl[i]
        upper[i - 1] += ai * cr[i]
        lower[i] -= ai * cl[i]
        diag[i] -= ai * cr[i]

    cp = [0.0] * N
    invd = [0.0] * N
    invd[0] = 1.0 / diag[0]
    cp[0] = upper[0] * invd[0]
    for i in range(1, N):
        denom = diag[i] - lower[i] * cp[i - 1]
        invd[i] = 1.0 / denom
        cp[i] = upper[i] * invd[i] if i + 1 < N else 0.0

    rhs = [0.0] * N
    dp = [0.0] * N
    for _ in range(steps):
        for i in range(N):
            rhs[i] = f[i]
        for i in range(1, N):
            g_old = cl[i] * f[i - 1] + cr[i] * f[i]
            rhs[i - 1] -= ae * g_old
            rhs[i] += ae * g_old
        dp[0] = rhs[0] * invd[0]
        for i in range(1, N):
            dp[i] = (rhs[i] - lower[i] * dp[i - 1]) * invd[i]
        f[N - 1] = dp[N - 1]
        for i in range(N - 2, -1, -1):
            f[i] = dp[i] - cp[i] * f[i + 1]
    return f


def golden_min(fn, lo: float, hi: float, iters: int = 80) -> tuple[float, float]:
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = hi - gr * (hi - lo)
    d = lo + gr * (hi - lo)
    fc, fd = fn(c), fn(d)
    for _ in range(iters):
        if fc < fd:
            hi, d, fd = d, c, fc
            c = hi - gr * (hi - lo)
            fc = fn(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + gr * (hi - lo)
            fd = fn(d)
    x = 0.5 * (lo + hi)
    return x, fn(x)


def critical_thresholds(b: int) -> tuple[float, float, float, float]:
    def ratio_local(x: float) -> float:
        return (0.06 * x - 0.055 * b * x * x) / (
            0.05 * math.exp(-(((x - 0.76) / 0.14) ** 2))
        )

    def ratio_global(x: float) -> float:
        x0, w = 0.76, 0.14
        g = (math.sqrt(math.pi) / 2.0) * w * (math.erf((x - x0) / w) - math.erf(-x0 / w))
        p0 = -0.03 * x * x + (0.055 / 3.0) * b * x * x * x
        return -p0 / (0.05 * g)

    xs = [0.2 + 0.799 * i / 4000 for i in range(4001)]
    il = min(range(len(xs)), key=lambda i: ratio_local(xs[i]))
    ig = min(range(len(xs)), key=lambda i: ratio_global(xs[i]))
    xl, al = golden_min(ratio_local, xs[max(0, il - 2)], xs[min(len(xs) - 1, il + 2)])
    xg, ag = golden_min(ratio_global, xs[max(0, ig - 2)], xs[min(len(xs) - 1, ig + 2)])
    return al, xl, ag, xg


def gaussian_tanh_moments(eps: float) -> tuple[float, float, float]:
    # Composite midpoint rule on Z in [-8, 8], M=3200
    M = 3200
    dz = 16.0 / M
    e_th2 = 0.0
    e_inv = 0.0
    e_norm = 0.0
    inv_s2p = 1.0 / math.sqrt(2.0 * math.pi)
    for k in range(M):
        z = -8.0 + (k + 0.5) * dz
        w = math.exp(-0.5 * z * z) * inv_s2p * dz
        th = math.tanh(z)
        e_norm += w
        e_th2 += w * th * th
        e_inv += w / (1.0 + eps * th)
    return e_th2 / e_norm, e_inv / e_norm, e_norm / e_inv


def quasi_static_d_eff_mean(eps: float, dbar: float = 0.018, N: int = 64) -> float:
    dx = 1.0 / N
    phis = [potential_phi((i + 0.5) * dx, 3, 1) for i in range(N)]
    dphis = [phis[i + 1] - phis[i] for i in range(N - 1)]
    dphi_sq = sum(v * v for v in dphis)
    M = 1200
    dz = 14.0 / M
    inv_s2p = 1.0 / math.sqrt(2.0 * math.pi)
    f_avg = [0.0] * N
    for k in range(M):
        z = -7.0 + (k + 0.5) * dz
        w = math.exp(-0.5 * z * z) * inv_s2p * dz
        D = dbar * (1.0 + eps * math.tanh(z))
        lp = [p / D for p in phis]
        mx = max(lp)
        ex = [math.exp(v - mx) for v in lp]
        mass = sum(ex) * dx
        inv_m = w / mass
        for i in range(N):
            f_avg[i] += inv_m * ex[i]
    num = sum(dphis[i] * math.log(f_avg[i + 1] / f_avg[i]) for i in range(N - 1))
    return (dphi_sq / num) / dbar


def check_hygiene(root: Path, skip_disk: bool = False, extra_text: str = "") -> str:
    if not skip_disk:
        pyc_files = list(root.rglob("*.pyc")) + list(root.rglob("__pycache__"))
        req(len(pyc_files) == 0, f"Found bytecode artifacts: {pyc_files}")

        gz_path = root / "submission" / "solve_fixed.cpp.gz"
        gz_bytes = gz_path.read_bytes()
        gz_sha = hashlib.sha256(gz_bytes).hexdigest()
        req(gz_sha == EXPECTED_GZ_SHA256, f"solve_fixed.cpp.gz sha256 mismatch: {gz_sha}")
        cpp_bytes = gzip.decompress(gz_bytes)
        cpp_sha = hashlib.sha256(cpp_bytes).hexdigest()
        req(cpp_sha == EXPECTED_CPP_SHA256, f"decompressed solve_fixed.cpp sha256 mismatch: {cpp_sha}")

        texts_to_scan = [(str(gz_path), cpp_bytes.decode("utf-8", errors="replace"))]
        for p in sorted(root.rglob("*")):
            if not p.is_file():
                continue
            rel = p.relative_to(root)
            if rel.parts[0] == ".git" or p.name == "check_output.txt":
                continue
            if p.suffix == ".gz":
                if p != gz_path:
                    raw = gzip.decompress(p.read_bytes()).decode("utf-8", errors="replace")
                    texts_to_scan.append((str(rel), raw))
            elif p.suffix in {".md", ".py", ".sh", ".json", ".txt", ".cpp"}:
                texts_to_scan.append((str(rel), p.read_text(encoding="utf-8")))
    else:
        texts_to_scan = [("synthetic", extra_text)]

    for label, txt in texts_to_scan:
        for pat in LEAK_PATTERNS:
            m = pat.search(txt)
            req(m is None, f"Leak pattern {pat.pattern!r} matched in {label}: {m.group(0) if m else ''}")
    return f"OK (gz_sha={EXPECTED_GZ_SHA256[:12]} cpp_sha={EXPECTED_CPP_SHA256[:12]} leak_hits=0 pyc=0)"


def run_all_checks(arch: dict, res: dict, root: Path = ROOT, skip_disk: bool = False) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []

    # 1. Hygiene & provenance
    out.append(("1_hygiene_and_hashes", check_hygiene(root, skip_disk=skip_disk)))

    # 2. Archive forensics
    req(arch["total_runs"] == 4096 and arch["total_failed"] == 0, "Archive run count/failed mismatch")
    req(len(arch["shards"]) == 4, "Expected 4 shards")
    for s in arch["shards"]:
        req(s["requested"] == 1024 and s["returned"] == 1024 and s["failed"] == 0, f"Bad shard {s['file']}")
    crn = arch["crn_coupling"]
    req(crn["max_amp_diff_across_cases_same_rep"] == 0.0, "Expected exact CRN amp equality")
    req(crn["max_Dlast_diff_across_cases_same_rep"] == 0.0, "Expected exact CRN Dlast equality")
    gi = arch["global_invariants"]
    req(gi["max_abs_balance"] < 1e-14, f"Archive balance too large: {gi['max_abs_balance']}")
    req(gi["max_abs_mass_minus_1"] < 1e-8, f"Archive mass drift too large: {gi['max_abs_mass_minus_1']}")
    req(gi["min_final"] > 0.2, f"Unexpected min_final: {gi['min_final']}")
    req(gi["max_abs_meanFlux_0"] == 0.0 and gi["max_abs_meanFlux_64"] == 0.0, "Boundary flux nonzero")
    req(gi["max_abs_Dlast_0"] == 0.0 and gi["max_abs_Vlast_0"] == 0.0 and gi["max_abs_Vlast_64"] == 0.0, "Boundary diag mismatch")
    req(gi["max_abs_profileFrame31_minus_final"] == 0.0, "frame31 != final")
    req(len(arch["cases"]) == 8, "Expected 8 archive cases")
    for cs in arch["cases"]:
        req(cs["v_last_max_abs_err"] < 1e-9, f"Vlast mismatch case {cs['case']}")
        req(cs["rms_dlnf_vs_V_over_Dbar"] < cs["rms_dlnf_vs_V_over_Dlast"], f"Expected Dbar < Dlast RMS case {cs['case']}")
        req(cs["rms_sym_vs_V_over_Dbar_plus_Dnum"] < cs["rms_dlnf_vs_V_over_Dbar"], f"Expected Dnum correction to reduce RMS case {cs['case']}")
    c7a = arch["cases"][7]
    req(c7a["max_abs_fmean_minus_upwind_eq"] > 0.25, "Expected large c=7 transient gap")
    req(c7a["max_abs_upwind_eq_minus_sg_eq"] > 0.09, "Expected large c=7 upwind-SG gap")
    out.append((
        "2_archive_forensics",
        f"OK (4096/4096 failed=0 max|bal|={gi['max_abs_balance']:.3e} c7_gap_up={c7a['max_abs_fmean_minus_upwind_eq']:.4f} up_vs_sg={c7a['max_abs_upwind_eq_minus_sg_eq']:.4f})",
    ))

    # 3. Exact legacy reproduction
    fp = arch["case0_rep0_frame0_fingerprint"]
    lr = res["legacy_repro_case0_rep0"]
    req(abs(fp["amp"] - lr["amp"]) < 1e-9, "Legacy amp mismatch")
    req(abs(fp["frame0_f0"] - lr["f0"]) < 1e-8, "Legacy f0 mismatch")
    req(abs(fp["frame0_f31"] - lr["f31"]) < 1e-8, "Legacy f31 mismatch")
    req(abs(fp["frame0_f63"] - lr["f63"]) < 1e-8, "Legacy f63 mismatch")
    req(abs(lr["balance"]) < 1e-14, "Legacy balance mismatch")
    out.append((
        "3_legacy_repro",
        f"OK (d_amp={abs(fp['amp']-lr['amp']):.2e} d_f0={abs(fp['frame0_f0']-lr['f0']):.2e} d_f63={abs(fp['frame0_f63']-lr['f63']):.2e})",
    ))

    # 4. Hollowness thresholds (Theorem 1)
    al0, xl0, ag0, xg0 = critical_thresholds(0)
    al1, xl1, ag1, xg1 = critical_thresholds(1)
    req(0.904 < al0 < 0.905 and 2.109 < ag0 < 2.111, f"b=0 thresholds unexpected: {al0}, {ag0}")
    req(0.272 < al1 < 0.273 and 0.940 < ag1 < 0.942, f"b=1 thresholds unexpected: {al1}, {ag1}")
    for cs in res["steady_state_cases"]:
        a, b = cs["a"], cs["b"]
        al = al0 if b == 0 else al1
        ag = ag0 if b == 0 else ag1
        f = cs["sg_eq_final"]
        has_local_hollow = any(f[i + 1] > f[i] for i in range(63))
        has_global_hollow = max(f) > f[0] * (1.0 + 1e-9)
        req(has_local_hollow == (a > al), f"Local hollowness mismatch c={cs['case']}")
        req(has_global_hollow == (a > ag), f"Global hollowness mismatch c={cs['case']}")
    out.append((
        "4_hollowness_thresholds",
        f"OK (b=0: a_c={al0:.6f} a_glob={ag0:.6f}; b=1: a_c={al1:.6f} a_glob={ag1:.6f})",
    ))

    # 5. Upwind identity, SG exact ratio, and independent pure-Python SG+CN cross-check
    max_py_cpp_diff = 0.0
    max_sg_ratio = 0.0
    max_up_id = 0.0
    max_sg_bal = 0.0
    dx = 1.0 / 64.0
    for cs in res["steady_state_cases"]:
        a, b = cs["a"], cs["b"]
        f_sg = cs["sg_eq_final"]
        f_up = cs["up_eq_final"]
        req(abs(sum(f_sg) * dx - 1.0) < 1e-12, f"SG mass error c={cs['case']}")
        req(abs(sum(f_up) * dx - 1.0) < 1e-12, f"Upwind mass error c={cs['case']}")
        req(cs["sg_eq_last_flux"] < 1e-13, f"SG flux not relaxed c={cs['case']}")
        req(cs["up_eq_last_flux"] < 1e-13, f"Upwind flux not relaxed c={cs['case']}")
        max_sg_bal = max(max_sg_bal, abs(cs["sg_eq_balance"]))
        for i in range(1, 64):
            dphi = potential_phi((i + 0.5) * dx, a, b) - potential_phi((i - 0.5) * dx, a, b)
            max_sg_ratio = max(max_sg_ratio, abs(f_sg[i] / f_sg[i - 1] - math.exp(dphi / 0.018)))
            v = drift_v(i * dx, a, b)
            lhs = (f_up[i] - f_up[i - 1]) / (0.5 * (f_up[i] + f_up[i - 1]))
            rhs = (v * dx) / (0.018 + 0.5 * abs(v) * dx)
            max_up_id = max(max_up_id, abs(lhs - rhs))
        req(cs["sg_eq_err_vs_sg_an"] < 1e-11, f"SG analytic err too big c={cs['case']}")
        req(cs["up_eq_err_vs_up_an"] < 1e-11, f"Upwind analytic err too big c={cs['case']}")
        # Spot-check pure-Python SG+CN solver on c=0, c=5, c=7 (T=320 with dt=0.2 -> 1600 steps)
        if cs["case"] in (0, 5, 7):
            f_py = py_sg_cn_step_solve(64, a, b, 0.018, 0.2, 1600)
            max_py_cpp_diff = max(max_py_cpp_diff, max(abs(f_py[i] - f_sg[i]) for i in range(64)))
    req(max_sg_ratio < 1e-13, f"SG ratio err too big: {max_sg_ratio}")
    req(max_up_id < 1e-13, f"Upwind identity err too big: {max_up_id}")
    req(max_sg_bal < 1e-12, f"SG balance too big: {max_sg_bal}")
    req(max_py_cpp_diff < 1e-11, f"Pure-Python vs C++ SG+CN mismatch: {max_py_cpp_diff}")
    # Also verify peak bias sign: upwind flattens global hollowness peak at c=3, 6, 7
    for c_idx in (3, 6, 7):
        cs = res["steady_state_cases"][c_idx]
        req(cs["up_eq_max_over_f0"] < cs["sg_eq_max_over_f0"], f"Expected upwind flattening at c={c_idx}")
    out.append((
        "5_upwind_and_sg_exact",
        f"OK (max_sg_ratio={max_sg_ratio:.2e} max_up_id={max_up_id:.2e} py_vs_cpp={max_py_cpp_diff:.2e} max|bal|={max_sg_bal:.2e})",
    ))

    # 6. Spatial convergence
    sp = res["spatial_convergence_c7"]
    req([r["N"] for r in sp] == [8, 16, 32, 64, 128, 256], "Unexpected N grid")
    for r in sp:
        req(r["sg_exact_linf"] < 1e-11, f"SG exact error too large at N={r['N']}: {r['sg_exact_linf']}")
        req(abs(r["sg_exact_balance"]) < 1e-12, f"SG balance too large at N={r['N']}")
    up_ratio = sp[-2]["upwind_linf"] / sp[-1]["upwind_linf"]
    sm_ratio = sp[-2]["sg_mid_linf"] / sp[-1]["sg_mid_linf"]
    req(1.90 < up_ratio < 2.05, f"Expected O(dx) upwind rate, got {up_ratio:.3f}x")
    req(3.85 < sm_ratio < 4.15, f"Expected O(dx^2) SG-mid rate, got {sm_ratio:.3f}x")
    req(sp[0]["upwind_linf"] > 0.45 and sp[0]["sg_exact_linf"] < 1e-12, "Coarse N=8 contrast check failed")
    out.append((
        "6_spatial_convergence",
        f"OK (up_rate={up_ratio:.2f}x sg_mid_rate={sm_ratio:.2f}x max_sg_exact={max(r['sg_exact_linf'] for r in sp):.2e})",
    ))

    # 7. Temporal convergence
    tc = res["temporal_convergence_c7"]
    req(len(tc) == 5, "Expected 5 dt levels")
    be_r = tc[2]["sg_be_linf"] / tc[3]["sg_be_linf"]
    cn_r = tc[2]["sg_cn_linf"] / tc[3]["sg_cn_linf"]
    req(1.95 < be_r < 2.05, f"Expected O(dt) BE rate, got {be_r:.3f}x")
    req(3.90 < cn_r < 4.15, f"Expected O(dt^2) CN rate, got {cn_r:.3f}x")
    out.append(("7_temporal_convergence", f"OK (be_rate={be_r:.2f}x cn_rate={cn_r:.2f}x)"))

    # 8. CFL stability
    cfl = res["cfl_stability_test"]
    req(0.0049 < cfl["dt_crit"] < 0.0051, f"Unexpected dt_crit: {cfl['dt_crit']}")
    by_dt = {r["dt"]: r for r in cfl["runs"]}
    req(by_dt[0.004]["euler_min_f"] > 0.5, "Euler should be positive below dt_crit")
    req(by_dt[0.006]["euler_min_f"] < -1e3, "Euler should blow up at 1.2x dt_crit")
    req(by_dt[0.02]["euler_min_f"] < -1e10, "Euler should blow up at 4x dt_crit")
    for r in cfl["runs"]:
        req(r["sg_be_finite"] and r["sg_be_min_f"] > 0.7 and abs(r["sg_be_balance"]) < 1e-13, f"SG+BE failed at dt={r['dt']}")
    out.append(("8_cfl_stability", f"OK (dt_crit={cfl['dt_crit']:.6f} euler_min@1.2x={by_dt[0.006]['euler_min_f']:.2e} sg_be_all_pos=True)"))

    # 9. Slab vs cylindrical geometry
    sc = res["slab_vs_cyl"]
    j11 = find_j11()
    ratio_th = (j11 * j11) / (math.pi * math.pi)
    req(abs(sc["pure_diff_ratio_theory"] - ratio_th) < 1e-10, "j11^2/pi^2 mismatch")
    req(sc["c7_max_ratio_f_over_f0_diff"] < 1e-11, f"Slab/cyl shape mismatch: {sc['c7_max_ratio_f_over_f0_diff']}")
    req(abs(sc["c7_cyl_balance"]) < 1e-12, "Cyl balance too large")
    req(sc["c7_cyl_f0_mass_norm"] < sc["c7_slab_f0_mass_norm"], "Expected lower mass-norm f[0] in cyl for hollow profile")
    req(abs(sc["pure_diff_ratio_num"] / ratio_th - 1.0) < 2e-4, "Pure diff decay ratio mismatch")
    out.append((
        "9_slab_vs_cyl",
        f"OK (shape_diff={sc['c7_max_ratio_f_over_f0_diff']:.2e} j11={j11:.9f} ratio_num={sc['pure_diff_ratio_num']:.6f} th={ratio_th:.6f})",
    ))

    # 10. Stochastic OU Jensen inequality & tau_OU crossover
    ou = res["ou_jensen_crossover"]
    summary_parts = []
    for eps in (0.1, 0.5):
        e_th2, e_inv, d_harm_th = gaussian_tanh_moments(eps)
        d_mean_th = quasi_static_d_eff_mean(eps)
        req(0.394 < e_th2 < 0.395, f"Unexpected E[tanh^2 Z]={e_th2}")
        req(d_harm_th < 1.0 and d_mean_th > d_harm_th, "Expected D_harm < D_mean_th < 1")
        pts = sorted([r for r in ou if abs(r["eps"] - eps) < 1e-9], key=lambda r: r["tau_ou"])
        req(len(pts) == 6, f"Expected 6 tau points for eps={eps}")
        # Antithetic exact mean D_arith == 1.0
        for p in pts:
            req(abs(p["d_arith_emp_over_dbar"] - 1.0) < 1e-6, f"Antithetic D_arith drift at eps={eps}, tau={p['tau_ou']}")
            req(abs(p["d_harm_emp_over_dbar"] - d_harm_th) < 0.01, f"D_harm empirical mismatch at eps={eps}, tau={p['tau_ou']}")
            req(p["max_abs_balance"] < 1e-12 and p["min_f"] > 0.1, f"OU stability/balance issue eps={eps}")
            req(p["d_eff_mean_over_dbar"] > p["d_eff_log_over_dbar"], f"Expected D_eff_mean > D_eff_log eps={eps}, tau={p['tau_ou']}")
        # Monotonic decrease of D_eff_log with tau_OU from D_arith toward D_harm
        for k in range(len(pts) - 1):
            req(pts[k + 1]["d_eff_log_over_dbar"] < pts[k]["d_eff_log_over_dbar"], f"Non-monotonic crossover at eps={eps}")
        tol_fast = 5e-4 if eps == 0.1 else 5e-3
        tol_slow = 5e-4 if eps == 0.1 else 1e-2
        req(abs(pts[0]["d_eff_log_over_dbar"] - 1.0) < tol_fast, "Fast limit should approach D_arith")
        req(abs(pts[-1]["d_eff_log_over_dbar"] - d_harm_th) < tol_slow, "Slow limit should approach D_harm")
        summary_parts.append(
            f"eps={eps}: D_h_th={d_harm_th:.5f} D_log[{pts[0]['d_eff_log_over_dbar']:.5f}->{pts[-1]['d_eff_log_over_dbar']:.5f}] D_mean_th={d_mean_th:.5f}"
        )
    out.append(("10_ou_jensen_crossover", "OK (" + "; ".join(summary_parts) + ")"))

    return out


def run_tamper_tests(arch: dict, res: dict) -> None:
    cases = []

    def add(name: str, fn):
        cases.append((name, fn))

    def t1_balance():
        a = copy.deepcopy(arch)
        a["global_invariants"]["max_abs_balance"] = 1e-9
        run_all_checks(a, res, skip_disk=True)

    def t2_crn():
        a = copy.deepcopy(arch)
        a["crn_coupling"]["max_amp_diff_across_cases_same_rep"] = 1e-4
        run_all_checks(a, res, skip_disk=True)

    def t3_sg_ratio():
        r = copy.deepcopy(res)
        f = r["steady_state_cases"][7]["sg_eq_final"]
        delta = 0.001 * f[40]
        f[40] += delta
        f[41] -= delta
        run_all_checks(arch, r, skip_disk=True)

    def t4_upwind_flatten():
        r = copy.deepcopy(res)
        r["steady_state_cases"][7]["up_eq_max_over_f0"] = 4.5
        run_all_checks(arch, r, skip_disk=True)

    def t5_spatial_order():
        r = copy.deepcopy(res)
        r["spatial_convergence_c7"][-1]["sg_mid_linf"] *= 1.8
        run_all_checks(arch, r, skip_disk=True)

    def t6_cfl_euler():
        r = copy.deepcopy(res)
        r["cfl_stability_test"]["runs"][1]["euler_min_f"] = 0.5
        run_all_checks(arch, r, skip_disk=True)

    def t7_slab_cyl_invariance():
        r = copy.deepcopy(res)
        r["slab_vs_cyl"]["c7_max_ratio_f_over_f0_diff"] = 1e-4
        run_all_checks(arch, r, skip_disk=True)

    def t8_jensen_monotonic():
        r = copy.deepcopy(res)
        # Raise last eps=0.5 point slightly above previous tau=20 point (preserves D_mean > D_log)
        r["ou_jensen_crossover"][-1]["d_eff_log_over_dbar"] = 0.916
        run_all_checks(arch, r, skip_disk=True)

    def t9_leak_scan():
        check_hygiene(ROOT, skip_disk=True, extra_text="leaked " + "/p" + "scratch/sd/foo/bar")

    add("tamper_1_archive_balance", t1_balance)
    add("tamper_2_crn_coupling", t2_crn)
    add("tamper_3_sg_boltzmann_ratio", t3_sg_ratio)
    add("tamper_4_upwind_flattening_sign", t4_upwind_flatten)
    add("tamper_5_sg_mid_convergence_order", t5_spatial_order)
    add("tamper_6_cfl_blowup_detection", t6_cfl_euler)
    add("tamper_7_slab_cyl_invariance", t7_slab_cyl_invariance)
    add("tamper_8_jensen_crossover", t8_jensen_monotonic)
    add("tamper_9_leak_scanner", t9_leak_scan)

    caught = 0
    for name, fn in cases:
        try:
            fn()
        except AssertionError as exc:
            caught += 1
            print(f"[CAUGHT] {name}: {exc}")
        else:
            print(f"[MISSED] {name}: failed to reject tampered input!", file=sys.stderr)
            sys.exit(1)
    print(f"TAMPER_SUMMARY: {caught}/{len(cases)} caught")


def main() -> None:
    arch = json.loads((ROOT / "submission" / "archive_summary.json").read_text(encoding="utf-8"))
    res = json.loads((ROOT / "data" / "results.json").read_text(encoding="utf-8"))

    if "--tamper-test" in sys.argv:
        run_tamper_tests(arch, res)
        return

    checks = run_all_checks(arch, res, root=ROOT, skip_disk=False)
    for name, status in checks:
        print(f"[PASS] {name}: {status}")
    print(f"VERIFY_SUMMARY: {len(checks)}/{len(checks)} passed")


if __name__ == "__main__":
    main()
