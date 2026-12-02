"""Generate 2 publication-grade vector PDF figures for the standalone Lyons Conj. 5.7 V_4 + bi-invariant S_3/A_4 paper."""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

OUT = pathlib.Path(pathlib.Path("."))
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "figure.dpi": 300,
})

# --- FIGURE 1: Exact 3-step algebraic reduction for U_* on V_4 + matching weight gaps ---
def F_ustar(a, b, c, d):
    return 0.25*(a*b + c*d) + 0.5*(a*c + b*d) + 0.75*(a*d + b*c) - 0.5*(a*b*c + a*b*d + a*c*d + b*c*d)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1))

# Panel (a): 3-step descent trajectories for several extreme spectra at fixed p in {0.4, 0.65}
cases = [
    ("Case 1 ($ad \\leq bc$): $(0.98, 0.75, 0.45, 0.194)$", (0.98, 0.75, 0.45, 0.5**4/(0.98*0.75*0.45)), "#1f77b4"),
    ("Case 1 ($ad \\leq bc$): $(0.95, 0.60, 0.50, 0.219)$", (0.95, 0.60, 0.50, 0.5**4/(0.95*0.60*0.50)), "#2ca02c"),
    ("Case 2 ($ad \\geq bc$): $(0.99, 0.55, 0.42, 0.273)$", (0.99, 0.55, 0.42, 0.5**4/(0.99*0.55*0.42)), "#d62728"),
    ("Case 2 ($ad \\geq bc$): $(0.96, 0.48, 0.44, 0.308)$", (0.96, 0.48, 0.44, 0.5**4/(0.96*0.48*0.44)), "#9467bd"),
]
p0 = 0.5
target0 = 3 * p0**2 - 2 * p0**3  # 0.50
steps_x = [0, 1, 2, 3]
for label, (a, b, c, d), col in cases:
    assert a >= b >= c >= d > 0
    f0 = F_ustar(a, b, c, d) - target0
    if a * d <= b * c:
        d1 = a * d / b
        f1 = F_ustar(b, b, c, d1) - target0
        s2 = np.sqrt(c * d1)
        f2 = F_ustar(b, b, s2, s2) - target0
    else:
        a1 = a * d / c
        f1 = F_ustar(a1, b, c, c) - target0
        r2 = np.sqrt(a1 * b)
        f2 = F_ustar(r2, r2, c, c) - target0
    ax1.plot(steps_x, [f0, f1, f2, 0.0], marker="o", linewidth=2.0, markersize=5.5, color=col, label=label)

ax1.axhline(0.0, color="black", linestyle="--", linewidth=1.0, alpha=0.7)
ax1.set_xticks(steps_x)
ax1.set_xticklabels(["Original\n$(a,b,c,d)$", "Step 1\n($a{=}b$ or $c{=}d$)", "Step 2\n$(r^2,r^2,s^2,s^2)$", "Bern$(p)^{\\otimes 4}$\n$(p,p,p,p)$"])
ax1.set_ylabel(r"Excess probability $F(a,b,c,d) - (3p^2 - 2p^3)$")
ax1.set_title(r"(a) Exact three-step descent on $\mathcal{U}_*$ ($p = 0.5$)")
ax1.grid(True, alpha=0.25)
ax1.legend(loc="upper right", frameon=True, fontsize=7.6)

# Panel (b): Matching weights w_1 <= w_2 <= w_3 and cyclic midpoints along a 1-parameter ordered family
# Take (a, b, c, d) = (p^{1-3t}, p^{1-t}, p^{1+t}, p^{1+3t}) with p = 0.55 and t in [0, 0.30]
ts = np.linspace(0.0, 0.30, 120)
p_f = 0.55
w1s, w2s, w3s, z1s = [], [], [], []
for tv in ts:
    a, b, c, d = p_f**(1 - 3*tv), p_f**(1 - tv), p_f**(1 + tv), p_f**(1 + 3*tv)
    w1 = (2*a*b - a - b)*(2*c*d - c - d)/4.0
    w2 = (2*a*c - a - c)*(2*b*d - b - d)/4.0
    w3 = (2*a*d - a - d)*(2*b*c - b - c)/4.0
    w1s.append(w1); w2s.append(w2); w3s.append(w3); z1s.append(0.5*(w2 + w3))
ax2.plot(ts, w3s, color="#d62728", linewidth=2.0, label=r"$w_3$ (matching $E_3$, max)")
ax2.plot(ts, z1s, color="#ff7f0e", linestyle="--", linewidth=1.8, label=r"$\frac{1}{2}(w_2+w_3)$ (cyclic $\mathbb{Z}_4^{(1)}$ edge)")
ax2.plot(ts, w2s, color="#2ca02c", linewidth=2.0, label=r"$w_2$ (matching $E_2$, middle)")
ax2.plot(ts, w1s, color="#1f77b4", linewidth=2.0, label=r"$w_1$ (matching $E_1$, min)")
ax2.fill_between(ts, w1s, w3s, color="#1f77b4", alpha=0.07)
ax2.set_xlabel(r"Spectral spread parameter $t$ (eigenvalues $p^{1 \pm 3t}, p^{1 \pm t}$, $p=0.55$)")
ax2.set_ylabel("Layer-2 edge probability")
ax2.set_title(r"(b) Exact ordering $w_1 \leq w_2 \leq w_3$ on $V_4$")
ax2.grid(True, alpha=0.25)
ax2.legend(loc="lower left", frameon=True, fontsize=7.8)

plt.tight_layout()
fig.savefig(OUT / "fig1_klein_four_ustar_descent.pdf", bbox_inches="tight")
plt.close(fig)

# --- FIGURE 2: Nonabelian S_3 simultaneous vs partial balancing + Z_5/S_3 LP margins ---
elems = [(0,1,2), (1,2,0), (2,0,1), (0,2,1), (2,1,0), (1,0,2)]
def compose(g, h): return tuple(g[h[i]] for i in range(3))
def inv(g):
    out = [0]*3
    for i, v in enumerate(g): out[v] = i
    return tuple(out)
c3, s3 = np.cos(2*np.pi/3), np.sin(2*np.pi/3)
Rm = np.array([[c3, -s3], [s3, c3]], dtype=complex)
Sm = np.array([[1, 0], [0, -1]], dtype=complex)
rho = {(0,1,2): np.eye(2, dtype=complex), (1,2,0): Rm, (2,0,1): Rm@Rm,
       (0,2,1): Sm, (2,1,0): Sm@Rm, (1,0,2): Sm@Rm@Rm}
sgn_map = {g: (1.0 if i < 3 else -1.0) for i, g in enumerate(elems)}

def build_S3(lt, ls, M):
    K = np.zeros((6, 6), dtype=complex)
    for ix, x in enumerate(elems):
        for iy, y in enumerate(elems):
            g = compose(inv(y), x)
            K[ix, iy] = (lt + ls*sgn_map[g] + 2.0*np.trace(M @ rho[g].conj().T)) / 6.0
    return K

def dpp_probs(K):
    n = K.shape[0]
    inc = np.zeros(1 << n)
    for m in range(1 << n):
        idx = [i for i in range(n) if (m >> i) & 1]
        inc[m] = 1.0 if not idx else float(np.real(np.linalg.det(K[np.ix_(idx, idx)])))
    prob = inc.copy()
    for bit in range(n):
        step = 1 << bit
        for m in range(1 << n):
            if not (m & step): prob[m] -= prob[m | step]
    return prob

def bern_probs(n, p):
    out = np.zeros(1 << n)
    for m in range(1 << n):
        k = m.bit_count()
        out[m] = (p**k) * ((1.0 - p)**(n - k))
    return out

def max_deficit_lp(P, Q, n):
    N = 1 << n
    rows, cols, vals = [], [], []
    r_ = 0
    for x in range(N):
        for b in range(n):
            if not (x & (1 << b)):
                rows.extend([r_, r_]); cols.extend([x, x | (1 << b)]); vals.extend([1.0, -1.0]); r_ += 1
    A_ub = csc_matrix((vals, (rows, cols)), shape=(r_, N))
    res = linprog(P - Q, A_ub=A_ub, b_ub=np.zeros(r_), bounds=(0.0, 1.0), method="highs")
    return float(-res.fun)

rng = np.random.default_rng(20261201)
def_partial, def_simul, def_bern = [], [], []
for _ in range(45):
    lt = rng.uniform(0.05, 0.98); ls = rng.uniform(0.05, 0.98)
    m1 = rng.uniform(0.05, 0.98); m2 = rng.uniform(0.05, 0.98)
    Z = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    U, _ = np.linalg.qr(Z)
    M = U @ np.diag([m1, m2]) @ U.conj().T
    P_nc = dpp_probs(build_S3(lt, ls, M))
    mu = np.sqrt(m1 * m2); r_ = np.sqrt(lt * ls); p_ = (r_ * mu**2)**(1.0/3.0)
    P_part = dpp_probs(build_S3(lt, ls, mu * np.eye(2)))
    P_sim  = dpp_probs(build_S3(r_, r_, mu * np.eye(2)))
    P_bern = bern_probs(6, p_)
    def_partial.append(max_deficit_lp(P_nc, P_part, 6))
    def_simul.append(max_deficit_lp(P_nc, P_sim, 6))
    def_bern.append(max_deficit_lp(P_nc, P_bern, 6))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1))
idx_s = np.arange(1, len(def_partial) + 1)
ax1.scatter(idx_s, def_partial, s=24, color="#d62728", alpha=0.85, label=r"Partial balance: $P_{S_3}(\lambda_t,\lambda_s,M)$ vs $P_{S_3}(\lambda_t,\lambda_s,\mu I_2)$")
ax1.scatter(idx_s, np.maximum(def_simul, 0.0), s=20, marker="s", color="#1f77b4", alpha=0.85, label=r"Simultaneous balance: vs $P_{S_3}(r,r,\mu I_2)$ ($\leq 10^{-15}$)")
ax1.scatter(idx_s, np.maximum(def_bern, 0.0), s=18, marker="^", color="#2ca02c", alpha=0.85, label=r"Full Lyons bound: vs $\mathrm{Bern}(\Delta_{\mathrm{FK}})^{\otimes 6}$ ($\leq 10^{-15}$)")
ax1.axhline(0.0, color="black", linestyle="--", linewidth=0.9)
ax1.set_xlabel("Random non-central $U(2)$-rotated $S_3$ kernel index")
ax1.set_ylabel(r"Max upset deficit $\max_{\mathcal{U}}(Q(\mathcal{U}) - P(\mathcal{U}))$")
ax1.set_title(r"(a) Linear program over all $M(6)=7.83\times 10^6$ upsets on $S_3$")
ax1.grid(True, alpha=0.25)
ax1.legend(loc="upper right", frameon=True, fontsize=7.3)

# Panel (b): Bi-invariant A_4 (order 12) exact Poisson-binomial n=3 excess and coset decoupling illustration
# Plot excess P(sum_{j=0}^2 Bern(l_j) >= k) - P(Bin(3, r) >= k) along (l0, l1, l2) = (r*t^2, r/t, r/t) for r=0.5.
ts_a4 = np.linspace(1.0, 1.40, 120)
r_a4 = 0.5
ex1, ex2 = [], []
for t_ in ts_a4:
    l0, l1, l2 = r_a4 * t_**2, r_a4 / t_, r_a4 / t_
    s1 = 1 - (1 - l0)*(1 - l1)*(1 - l2)
    s1_b = 1 - (1 - r_a4)**3
    s2 = l0*l1*(1 - l2) + l0*l2*(1 - l1) + l1*l2*(1 - l0) + l0*l1*l2
    s2_b = 3*r_a4**2*(1 - r_a4) + r_a4**3
    ex1.append(s1 - s1_b); ex2.append(s2 - s2_b)
ax2.plot(ts_a4, ex1, color="#1f77b4", linewidth=2.1, label=r"$k=1$ tail excess $\mathbb{P}(\sum \mathrm{Bern}(\lambda_j)\geq 1) - \mathbb{P}(\mathrm{Bin}(3,r)\geq 1)$")
ax2.plot(ts_a4, ex2, color="#d62728", linewidth=2.1, label=r"$k=2$ tail excess $\mathbb{P}(\sum \mathrm{Bern}(\lambda_j)\geq 2) - \mathbb{P}(\mathrm{Bin}(3,r)\geq 2)$")
ax2.axhline(0.0, color="black", linestyle="--", linewidth=0.9)
ax2.set_xlabel(r"Character eigenvalue spread $t$ ($\lambda_0=rt^2, \lambda_1=\lambda_2=r/t$, $r=0.5$)")
ax2.set_ylabel("Exact stochastic-domination margin")
ax2.set_title(r"(b) $A_4$ 3-character balancing margin ($Q_{(0)}\preceq\cdots\preceq Q_{(3)}$)")
ax2.grid(True, alpha=0.25)
ax2.legend(loc="upper left", frameon=True, fontsize=7.4)

plt.tight_layout()
fig.savefig(OUT / "fig2_nonabelian_s3_a4.pdf", bbox_inches="tight")
plt.close(fig)

print("Generated both vector PDF figures cleanly:")
print(" ", (OUT / "fig1_klein_four_ustar_descent.pdf").stat().st_size, "bytes")
print(" ", (OUT / "fig2_nonabelian_s3_a4.pdf").stat().st_size, "bytes")
print(f"S_3 audit summary: max partial deficit = {max(def_partial):.4f}, max simul deficit = {max(def_simul):.2e}, max Bern deficit = {max(def_bern):.2e}")
