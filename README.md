# PC-3144: Audit, Scharfetter–Gummel Repair, and Exact Stochastic Transport Theorems for the Synthetic `trace` Impurity-Hollowness Model

Partial result for Physics Commons problem [`PC-3144` / `PC-003144`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3144) (*Quantitative prediction of outward turbulent convection and hollow light-impurity profiles in tokamaks*).

> **Lineage & Scope Disclosure:** The audited C++ solver belongs to the synthetic **`fam18`** family (`edge()` function), whose other branches serve sibling problems `PC-3143` (`pellet` branch) and `PC-3149` (`else` branch). This submission is strictly a **partial result**: it audits and repairs the 1D synthetic radial advection–diffusion model and proves exact analytical equilibrium, numerical-diffusion, geometry, and stochastic-Jensen theorems for that model. It does **not** perform first-principles gyrokinetic simulations or fit experimental boron/calcium profiles from ASDEX Upgrade or Alcator C-Mod.

---

## 1. Forensic Audit of the 4,096-Run Archive (`edge()` `trace` Branch)

All four shards (`results_0..3.json`, `4 × 1024 = 4,096` runs across `8` control cases `a = case % 4 ∈ {0,1,2,3}`, `b = case / 4 ∈ {0,1}`, `512` replicates each, `failed = 0`) were audited and summarized in [`submission/archive_summary.json`](submission/archive_summary.json).

- **Reproducibility:** Recompiling the archived `solve.cpp` (6,004 B, SHA-256 `eb9117c3be7b989bfe373b042ef57ac9814f60a81a3755320133a23330f0ece7`) reproduces `case=0, rep=0` frame 0 (`t = 0.4`) bit-for-bit (`diff = 0.0`), and the portable replacement [`submission/solve_fixed.cpp.gz`](submission/solve_fixed.cpp.gz) reproduces it to the archive's `setprecision(9)` truncation (`|Δamp| = 2.08×10⁻¹⁰`, `|Δf[0]| = 2.90×10⁻⁹`, `|Δf[63]| = 4.76×10⁻¹⁰`).
- **Exact conservation:** Reflecting zero-flux boundaries (`g[0] = g[N] = 0`, `s = 0`) yield `max|balance| = 4.885×10⁻¹⁵`, `max|mass - 1| = 8.906×10⁻¹⁰`, `min(final) = 0.211295`, and `frame[31] == final` identically across all 4,096 runs.

### Defects and Modeling Limitations Identified

| Finding | Location / Evidence | Impact & Fix |
| :--- | :--- | :--- |
| **Transient truncation** (`T = 12.8`) | `n=32000, dt=0.0004`; spectral gap `λ₁` gives `τ₁ = 4.48–9.07` (`exp(-T/τ₁) = 0.057–0.244`) | At `c=7`, `max|f̄(12.8) - f_eq^up| = 0.29032` and `max|f̄(12.8) - f_eq^SG| = 0.39344`; core density first *rises* (`1.000 → 1.069` at `t=3.2`) before tunneling across the barrier at `x ≈ 0.56` (`max|flux_31| = 0.00558`). Fixed via implicit CN integration to `T = 320`. |
| **Upwind numerical diffusion** (`D_num = |V|Δx/2`) | First-order upwind `V>=0 ? left : right`, `max|Pe| = 0.118` at `c=7` (`amp=1`) | Systematic flattening of hollow peaks by `O(Δx)`: at `c=7, N=64`, equilibrium `max(f)/f[0]` drops from `4.0650` (exact) to `3.7996` (`L∞` error `0.0934`, ensemble-mean `0.1031`). Fixed via Scharfetter–Gummel exponential fitting. |
| **Instantaneous `Dlast` diagnostic** | `Dlast` stores step `n-1` only (`std/mean = 0.0655`, range `[0.900, 1.100]`) | Comparing `∂ₓ ln f(T)` to `V/Dlast` injects ±6.6% noise because `τ_OU = 0.0398 ≪ τ₁`. At relaxed `c=5`, switching `Dlast → D̄` cuts RMS log-slope residual `3.6×` (`0.0554 → 0.0154`), and `D̄ → D̄ + D_num` cuts it further to `0.0124`. Fixed by recording `D_arith`, `D_harm`, `D_last`, and `max|flux|`. |
| **Boundary discontinuity & zero slots** | `if (i==N) V=0`, unassigned `dif[0], conv[0]` | `V(1⁻) = -0.0600` (`c=0`) up to `+0.00294` (`c=7`) jumps discontinuously to `0` at the outer wall; `Dlast[0] = Vlast[0] = 0` across all runs. |
| **OU innovation truncation** | `fluct = 0.99*fluct + 0.141067*G` | `√(1 - 0.99²) = 0.1410673598`, leaving a `5.08×10⁻⁶` stationary variance deficit. Fixed to exact `√(1 - φ²)`. |
| **CRN coupling across cases** | `rng(1000003*n + r)` omits `c` | Exact common random numbers across all 8 cases for fixed `rep` (`max|Δamp| = max|ΔDlast| = 0.0`); valid for paired contrasts, must not be treated as `4,096` independent draws. |
| **Slab vs cylindrical divergence** | `∂_t f + ∂_x g = 0` (slab `V'=1`) | Omits tokamak radial Jacobian `V'(r) = r`. Preserves steady-state shape `f/f[0]`, slows transient diffusion by `j₁,₁²/π² = 1.4876×`, and alters mass-normalized `f[0]`. Fixed via `--geom cyl`. |
| **Dead code & portability** | `<bits/stdc++.h>`, unused `sum, torque`, unused `phase, p` | Replaced with portable ISO C++17 headers; compiles with zero warnings under `-Wall -Wextra -Wpedantic -Werror`. |

---

## 2. Exact Archive Summary (`N = 64, T = 12.8, 512 reps/case`)

| Case `(a, b)` | `V>0` interval | `τ₁` (`amp=1`) | `f̄[0] ± SE` | `f̄[63] ± SE` | `max(f̄)/f̄[0]` | `max|f̄ - f_eq^up|` | `max|f_eq^up - f_eq^SG|` | RMS `dlnf-V/Dlast` | RMS `dlnf-V/D̄` | RMS `sym-V/(D̄+D_num)` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0 (0,0)` | none | `4.4805` | `1.5215 ± 0.0031` | `0.3240 ± 0.0026` | `1.0000` | `0.05266` | `0.00723` | `0.1731` | `0.1497` | `0.1196` |
| `1 (1,0)` | `[0.703, 0.781]` | `5.5329` | `1.3820 ± 0.0024` | `0.5720 ± 0.0021` | `1.0000` | `0.05076` | `0.00510` | `0.1350` | `0.1222` | `0.1115` |
| `2 (2,0)` | `[0.625, 0.859]` | `6.8157` | `1.2237 ± 0.0016` | `0.9485 ± 0.0003` | `1.0000` | `0.01886` | `0.00536` | `0.0959` | `0.0546` | `0.0501` |
| `3 (3,0)` | `[0.594, 0.891]` | `8.1987` | `1.0667 ± 0.0011` | `1.4351 ± 0.0024` | `1.5688` | `0.07349` | `0.03972` | `0.2176` | `0.1716` | `0.1242` |
| `4 (0,1)` | none | `5.4347` | `1.2914 ± 0.0018` | `0.7146 ± 0.0015` | `1.0000` | `0.03851` | `0.00206` | `0.0896` | `0.0853` | `0.0806` |
| `5 (1,1)` | `[0.625, 0.953]` | `6.6447` | `1.1380 ± 0.0011` | `1.1839 ± 0.0015` | `1.0432` | `0.00245` | `0.00341` | `0.0554` | `0.0154` | `0.0124` |
| `6 (2,1)` | `[0.578, 0.984]` | `7.9082` | `0.9862 ± 0.0006` | `1.7847 ± 0.0056` | `1.8097` | `0.10176` | `0.03516` | `0.2215` | `0.1854` | `0.1524` |
| `7 (3,1)` | `[0.563, 0.984]` | `9.0658` | `0.8507 ± 0.0006` | `2.4582 ± 0.0096` | `2.8896` | `0.29032` | `0.10312` | `0.5129` | `0.4759` | `0.3954` |

Mean sampled amplitude: `⟨amp⟩ = 0.997282` (`min = 0.700643`, `max = 1.299953`). At the final step, `⟨Dlast[1]/D̄⟩ = 1.000208 ± 0.065538` and `⟨D̄/Dlast[1]⟩ = 1.004124` (`D_harm/D_arith = 0.995893`).

---

## 3. Exact Mathematical Theorems & Numerical Verification

### Theorem 1 — Zero-Flux Equilibrium, Hollowness Thresholds, and Jacobian Invariance

For any smooth positive radial Jacobian $V'(\rho) > 0$, zero source, reflecting boundaries ($\Gamma_Z(0)=\Gamma_Z(1)=0$), and deterministic $D(\rho) > 0$, any steady state of $\partial_t n_Z + (V')^{-1}\partial_\rho(V'\Gamma_Z)=0$ satisfies $\Gamma_Z(\rho) \equiv 0$, hence
$$\partial_\rho \ln n_Z(\rho) = \frac{V(\rho)}{D(\rho)}, \qquad n_Z(\rho) = n_Z(0)\exp\!\left(\int_0^\rho \frac{V(y)}{D(y)}\,dy\right).$$
Therefore the profile shape $n_Z(\rho)/n_Z(0)$ is **invariant** under changing slab ($V'=1$) to cylindrical ($V'=\rho$) geometry, while the transient pure-diffusion fundamental rate scales as $\lambda_1^{\mathrm{cyl}}/\lambda_1^{\mathrm{slab}} = j_{1,1}^2/\pi^2 = 1.487595$ (with $j_{1,1} = 3.831705970$ the first positive root of $J_1$).

For $V(x) = -0.06x + 0.05a\,e^{-((x-0.76)/0.14)^2} + 0.055bx^2$ and spatially constant $D_0 > 0$:
- **Local hollowness** ($\exists x \in (0,1): \partial_x \ln n_Z > 0 \iff V(x) > 0$): $a > a_c(b)$, with $a_c(0) = 0.904162$ ($x^* = 0.746879$) and $a_c(1) = 0.272243$ ($x^* = 0.778818$). Thus `c = 1,2,3,5,6,7` are locally hollow.
- **Global hollowness** ($\max_x n_Z(x) > n_Z(0) \iff \max_x \Phi(x) > 0$, independent of $D_0$): $a > a_{\mathrm{glob}}(b)$, with $a_{\mathrm{glob}}(0) = 2.110024$ ($x_{\max} = 0.876786$) and $a_{\mathrm{glob}}(1) = 0.941167$ ($x_{\max} = 0.950984$). Thus `c = 3,5,6,7` are globally hollow while `c = 1,2` exhibit an inverted mid-radius slope without surpassing the core peak.

Numerical check (`T = 320`, `SGExact+CN`, `c = 7`): `max|f_slab/f_slab[0] - f_cyl/f_cyl[0]| = 2.16×10⁻¹³` (while mass-normalized `f[0]` shifts from `0.680374` to `0.521346`), and pure-diffusion decay ratio `λ₁^cyl/λ₁^slab = 1.487537` vs `1.487595` (`0.004%` error).

### Theorem 2 — Exact Upwind Cell-Péclet Identity vs Scharfetter–Gummel Fitting

For first-order upwind flux $g_i^{\mathrm{up}} = -D(f_i - f_{i-1})/\Delta x + V_i(f_{i-1}\mathbf{1}_{V_i\ge 0} + f_i\mathbf{1}_{V_i<0})$ with cell Péclet number $\mathrm{Pe}_i = V_i\Delta x / D$, zero flux ($g_i^{\mathrm{up}} = 0$) satisfies the exact identity
$$\frac{f_i - f_{i-1}}{(f_i + f_{i-1})/2} = \frac{V_i\Delta x}{D + \frac{1}{2}|V_i|\Delta x} \qquad \forall\,\mathrm{Pe}_i \in \mathbb{R},$$
quantifying the artificial diffusion $D_{\mathrm{num}} = \frac{1}{2}|V_i|\Delta x$ that systematically flattens both hollow peaks and inward-peaked cores by $O(\Delta x)$.

Replacing upwind with Scharfetter–Gummel exponential fitting (Scharfetter & Gummel, 1969),
$$g_i^{\mathrm{SG}} = \frac{D_i}{\Delta x}\bigl[B(-\mathrm{Pe}_i)f_{i-1} - B(\mathrm{Pe}_i)f_i\bigr], \qquad B(z) = \frac{z}{e^z - 1} > 0,$$
gives $g_i^{\mathrm{SG}} = 0 \iff f_i/f_{i-1} = e^{\mathrm{Pe}_i}$ identically for all $\mathrm{Pe}_i \in \mathbb{R}$, eliminating $D_{\mathrm{num}}$. With exact potential increment $\Delta\Phi_i = \int_{x_{i-1/2}}^{x_{i+1/2}} V(y)\,dy$, the discrete steady state reproduces the continuum cell-midpoint equilibrium to machine precision independent of $N$.

**Spatial convergence (`c = 7, amp = 1.0, T = 320`):**

| `N` | `max|Pe|` | `Upwind+CN` $L_\infty$ (ratio) | `SG-mid+CN` $L_\infty$ (ratio) | `SG-exact+CN` $L_\infty$ | `H_up` | `H_sg` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `8` | `0.9387` | `4.749×10⁻¹` (–) | `3.367×10⁻²` (–) | `2.145×10⁻¹³` | `2.7330` | `3.9474` |
| `16` | `0.4694` | `3.090×10⁻¹` (`1.54×`) | `1.228×10⁻²` (`2.74×`) | `5.982×10⁻¹³` | `3.2152` | `4.0356` |
| `32` | `0.2347` | `1.752×10⁻¹` (`1.76×`) | `3.329×10⁻³` (`3.69×`) | `4.363×10⁻¹⁴` | `3.5732` | `4.0575` |
| `64` | `0.1181` | `9.340×10⁻²` (`1.88×`) | `8.470×10⁻⁴` (`3.93×`) | `2.159×10⁻¹²` | `3.7996` | `4.0650` |
| `128` | `0.0591` | `4.826×10⁻²` (`1.94×`) | `2.124×10⁻⁴` (`3.99×`) | `2.314×10⁻¹²` | `3.9288` | `4.0681` |
| `256` | `0.0296` | `2.454×10⁻²` (`1.97×`) | `5.311×10⁻⁵` (`4.00×`) | `9.814×10⁻¹³` | `3.9981` | `4.0695` |

Across all `8` cases at `N = 64, T = 320`, `max|upwind identity err| ≤ 1.98×10⁻¹⁵`, `max|SG ratio err| ≤ 2.00×10⁻¹⁵`, and `max|flux| ≤ 1.44×10⁻¹⁵`.

**Temporal convergence (`c = 7, N = 64, T = 2.0`) & CFL stability (`amp = 1.3, T = 0.5, Δt_crit = 0.004990`):**
- `dt` halving (`0.04 → 0.0025`): `SG+BE` scales cleanly as **`2.00×` (`O(Δt)`)**; `SG+CN` scales cleanly as **`4.00×` (`O(Δt²)`)**.
- At `Δt = 0.004` (`0.80× Δt_crit`): explicit Euler stays positive (`min f = 0.7852`). At `Δt = 0.006` (`1.20×`), `0.02` (`4.01×`), and `0.2` (`40.08×`), explicit Euler goes severely negative (`-1.153×10⁵`, `-3.459×10¹⁵`, `-33.46`), whereas M-matrix `SG+BE` remains strictly positive (`min f = 0.7808–0.7855`) and conservative (`|balance| ≤ 1.33×10⁻¹⁵`).

### Theorem 3 — Stochastic OU Diffusivity Jensen Inequality & `τ_OU` Crossover

For $D_0(t) = \bar D_0(1 + \varepsilon\tanh\xi_t)$ with stationary $\xi_t \sim \mathcal{N}(0,1)$, symmetry gives $D_{\mathrm{arith}} = \langle D_0 \rangle = \bar D_0$, while strict convexity of $x \mapsto 1/x$ gives the Jensen shift
$$\langle 1/D_0 \rangle > 1/\bar D_0 \implies D_{\mathrm{harm}} \equiv \frac{1}{\langle 1/D_0 \rangle} < D_{\mathrm{arith}} = \bar D_0.$$
Exact Gaussian integration yields $\mathbb{E}[\tanh^2 Z] = 0.394294$, giving $D_{\mathrm{harm}}/\bar D_0 = 0.996047$ at $\varepsilon = 0.1$ (`+0.397%` in $1/D$) and $0.894429$ at $\varepsilon = 0.5$ (`+11.803%` in $1/D$).

- **Fast limit ($\tau_{\mathrm{OU}} \ll \tau_1$):** Homogenization gives $\partial_x \ln \bar f \to V(x)/D_{\mathrm{arith}}$. The archive sits here ($\tau_{\mathrm{OU}} = 0.0398 \ll \tau_1 = 9.07$).
- **Slow / quasi-static limit ($\tau_{\mathrm{OU}} \gg \tau_1$):** Instantaneous zero-flux equilibration yields $\langle \partial_x \ln f \rangle \to V(x)/D_{\mathrm{harm}}$ (steeper/more hollow), while the ensemble-mean profile satisfies $\langle f_{\mathrm{eq}}(x; D_0) \rangle = \mathbb{E}[e^{\Phi(x)/D_0}/Z(D_0)]$, whose effective slope diffusivity $D_{\mathrm{eff}}^{\mathrm{mean}}$ stays strictly **above** $D_{\mathrm{harm}}$ due to normalization covariance ($0.996341$ vs $0.996047$ at $\varepsilon=0.1$; $0.912510$ vs $0.894429$ at $\varepsilon=0.5$).

Antithetic-variate `SGExact+CN` sweeps (`c = 7`, exact `⟨D_arith⟩/D̄ = 1.000000` across all rows):

| `ε` | `τ_OU` | `D_harm_emp/D̄` | `D_eff_log/D̄` | `D_eff_mean/D̄` | `max|balance|` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.1` | `0.0398` | `0.996026` | `0.999902` | `0.999941` | `1.5×10⁻¹³` |
| `0.1` | `0.25` | `0.996031` | `0.999490` | `0.999675` | `4.9×10⁻¹⁴` |
| `0.1` | `1.0` | `0.996112` | `0.998650` | `0.999058` | `5.3×10⁻¹⁴` |
| `0.1` | `5.0` | `0.996022` | `0.997367` | `0.997956` | `1.2×10⁻¹⁴` |
| `0.1` | `20.0` | `0.996250` | `0.996794` | `0.997247` | `2.0×10⁻¹⁴` |
| `0.1` | `100.0` | `0.996005` | `0.996092` | `0.996448` | `4.9×10⁻¹⁴` |
| `0.5` | `0.0398` | `0.894394` | `0.997554` | `0.998539` | `9.7×10⁻¹⁴` |
| `0.5` | `0.25` | `0.893716` | `0.987337` | `0.992271` | `5.1×10⁻¹⁴` |
| `0.5` | `1.0` | `0.894008` | `0.965335` | `0.977628` | `3.0×10⁻¹⁴` |
| `0.5` | `5.0` | `0.891809` | `0.930866` | `0.951703` | `1.1×10⁻¹³` |
| `0.5` | `20.0` | `0.896175` | `0.913228` | `0.934389` | `3.6×10⁻¹⁴` |
| `0.5` | `100.0` | `0.897113` | `0.901058` | `0.920166` | `9.1×10⁻¹⁴` |

---

## 4. Boundary to the Open Physics Problem (`PC-3144`)

In an axisymmetric tokamak, the trace-impurity peaking factor is decomposed into turbulent thermodiffusion, pure/curvature pinch, rotodiffusion, and neoclassical terms, $R V_Z/D_Z = C_T (R/L_{T_Z}) + C_P + C_u u' + R V_Z^{\mathrm{nc}}/D_Z$ (Angioni et al. 2009, 2021). Primary literature establishes that:
- Neutral-beam fast ions reduce or reverse inward light-impurity convection in strongly NBI-heated ASDEX Upgrade discharges (Manas et al. 2020), while ITG/TEM interplay and polarization-pinch physics can produce hollow low-Z profiles (Angioni et al. 2011; Kappatou et al. 2019; Palade 2023).
- In RF-heated (NBI-free) Alcator C-Mod EDA H-mode, Bayesian inference (BITE) isolates outward mid-radius Ca convection and reveals strong sensitivity to collision operators and turbulence closures (Sciortino et al. 2020, 2021; see also Manas et al. 2017; Casson et al. 2015 [online 2014]).
- As restated in Yoshida et al. (2025), parameter-free quantitative prediction of the sign and magnitude of $V_Z$ across both NBI-heated AUG and RF-heated C-Mod within experimental uncertainties remains open.

Everything proved in Sections 1–3 concerns the 1D synthetic transport PDE (`edge()` `trace` branch) and its numerical discretization — it provides an exact diagnostic, solver repair, and stochastic-averaging baseline, **not** a solution to the first-principles gyrokinetic problem.

---

## 5. Reproduction & Verification

```bash
bash verify.sh              # pure Python 3 stdlib (PYTHONDONTWRITEBYTECODE=1); 10/10 checks
python3 verify.py --tamper-test  # 9/9 fail-closed tamper tests
# Optional C++17 rebuild check:
gzip -dc submission/solve_fixed.cpp.gz > /tmp/solve_fixed.cpp
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror /tmp/solve_fixed.cpp -o /tmp/solve_fixed
/tmp/solve_fixed --selftest
```

Contents:
- `README.md` — this report.
- `submission/solve_fixed.cpp.gz` — portable, zero-warning C++17 repaired solver (SG-exact/SG-mid/Upwind, CN/BE/Euler, slab/cyl, exact OU).
- `submission/archive_summary.json` — compact forensic summary and SHA-256 provenance of the 4,096-run archive.
- `data/results.json` — deterministic benchmark output of `solve_fixed --suite`.
- `verify.py`, `verify.sh`, `check_output.txt` — pure-Python stdlib verifier (with independent SG+CN Thomas solver) and exact verification transcript.
- `log.md` — concise work log.

---

## 6. References

All DOIs verified via OpenAlex metadata lookup during this audit:

1. A. Kappatou, R. M. McDermott, C. Angioni et al., *Nucl. Fusion* **59**, 056014 (2019), https://doi.org/10.1088/1741-4326/ab013a
2. D. I. Palade, *Nucl. Fusion* **63**, 046007 (2023), https://doi.org/10.1088/1741-4326/acb959
3. F. Sciortino, N. T. Howard, R. Reksoatmodjo et al., *Nucl. Fusion* **61**, 126060 (2021), https://doi.org/10.1088/1741-4326/ac32f2
4. M. Yoshida, R. M. McDermott, C. Angioni et al., *Nucl. Fusion* **65**, 033001 (2025), https://doi.org/10.1088/1741-4326/ad8ced
5. P. Manas, A. Kappatou, C. Angioni et al., *Nucl. Fusion* **60**, 056005 (2020), https://doi.org/10.1088/1741-4326/ab77e8
6. F. Sciortino, N. T. Howard, E. S. Marmar et al., *Nucl. Fusion* **60**, 126014 (2020), https://doi.org/10.1088/1741-4326/abae85
7. C. Angioni, E. Fable, M. Greenwald et al., *Plasma Phys. Control. Fusion* **51**, 124017 (2009), https://doi.org/10.1088/0741-3335/51/12/124017
8. C. Angioni, R. M. McDermott, E. Fable et al., *Nucl. Fusion* **51**, 023006 (2011), https://doi.org/10.1088/0029-5515/51/2/023006
9. C. Angioni, *Plasma Phys. Control. Fusion* **63**, 073001 (2021), https://doi.org/10.1088/1361-6587/abfc9a
10. F. J. Casson, C. Angioni, E. A. Belli et al., *Plasma Phys. Control. Fusion* **57**, 014031 (2015; online 2014), https://doi.org/10.1088/0741-3335/57/1/014031
11. P. Manas, W. A. Hornsby, C. Angioni, Y. Camenen, and A. G. Peeters, *Plasma Phys. Control. Fusion* **59**, 035002 (2017), https://doi.org/10.1088/1361-6587/aa52ea
12. D. L. Scharfetter and H. K. Gummel, *IEEE Trans. Electron Devices* **16**, 64–77 (1969), https://doi.org/10.1109/T-ED.1969.16566
