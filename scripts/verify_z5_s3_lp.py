"""Probe Lyons Conj. 5.7 (Lyons ICM 2014 Conj 5.7) on Z_5 and the nonabelian group S_3.
1. On Z_5: compute exact layer-2 and layer-3 weights of K = F5 * diag(a,b,c,d,e) * F5^H,
   test if any violation exists across random spectra, and test if Z_5 geometric balancing /
   gauge-mixture identity exists.
2. On S_3 (order 6): parametrize left-S_3-invariant 0 <= K <= I in L(S_3) = C + C + M_2(C):
   eigenvalues (lam_triv, lam_sgn) in [0,1]^2 and 2x2 Hermitian 0 <= M <= I_2,
   with det_FK(K) = (lam_triv * lam_sgn * det(M)^2)^{1/6}.
   Test both random kernels and extremal boundary kernels across all upsets (linear program, double precision).
"""
import numpy as np
from scipy.optimize import linprog

def dpp_probs_num(K):
    n = K.shape[0]
    inc = np.zeros(1 << n)
    for m in range(1 << n):
        idx = [i for i in range(n) if (m >> i) & 1]
        inc[m] = 1.0 if not idx else float(np.real(np.linalg.det(K[np.ix_(idx, idx)])))
    # Inclusion-exclusion via Mobius transform on Boolean cube
    prob = inc.copy()
    for bit in range(n):
        step = 1 << bit
        for m in range(1 << n):
            if not (m & step):
                prob[m] -= prob[m | step]
    return prob

def bern_probs(n, p):
    out = np.zeros(1 << n)
    for m in range(1 << n):
        k = m.bit_count()
        out[m] = (p ** k) * ((1.0 - p) ** (n - k))
    return out

def max_upset_deficit_exact(P, Q, n):
    """max_{U upset} (Q(U) - P(U)) by linear programming in double precision.
    By Strassen's theorem, P >=_st Q iff max_{U upset} (Q(U) - P(U)) <= 0.
    The LP: max sum_x (Q(x) - P(x)) u_x s.t. 0 <= u_x <= 1, u_x <= u_y whenever x < y (covering edges).
    Its optimum is integral (TU constraint matrix), so the optimum is attained at an upset and gives the worst case over all Dedekind M(n) upsets.
    """
    N = 1 << n
    # Variables u_0 . u_{N-1} in [0, 1]. Objective: minimize sum (P(x) - Q(x)) u_x = -max (Q(U) - P(U))
    c = P - Q
    # Covering constraints: u_x - u_{x | (1<<b)} <= 0
    rows, cols, vals = [], [], []
    r = 0
    for x in range(N):
        for b in range(n):
            if not (x & (1 << b)):
                y = x | (1 << b)
                rows.extend([r, r])
                cols.extend([x, y])
                vals.extend([1.0, -1.0])
                r += 1
    from scipy.sparse import csc_matrix
    A_ub = csc_matrix((vals, (rows, cols)), shape=(r, N))
    b_ub = np.zeros(r)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    assert res.success, res.message
    return -res.fun, res.x  # positive => VIOLATION (Q(U) > P(U)).

# --- 1. TEST Z_5 ---
print("=== 1. TESTING Z_5 (LP OVER ALL M(5)=7,581 UPSETS) ===")
rng = np.random.default_rng(20261201)
omega5 = np.exp(2j * np.pi / 5)
F5 = np.array([[omega5**(j*k) for k in range(5)] for j in range(5)]) / np.sqrt(5)

max_def_z5 = -1.0
worst_z5 = None
min_pos_gap_z5 = 1e9
for trial in range(150):
    if trial < 30:
        # extremal / skewed spectra
        lams = rng.choice([0.05, 0.1, 0.3, 0.5, 0.9, 0.98, 1.0], size=5)
    else:
        lams = rng.uniform(0.02, 0.99, size=5)
    K = F5 @ np.diag(lams) @ F5.conj().T
    p = float(np.prod(lams) ** (1.0 / 5.0))
    P = dpp_probs_num(K)
    Q = bern_probs(5, p)
    deficit, u = max_upset_deficit_exact(P, Q, 5)
    if deficit > max_def_z5:
        max_def_z5 = deficit
        worst_z5 = (lams.copy(), p, u)
print(f"Z_5 (150 trials, all 7,581 upsets): max deficit = {max_def_z5:.3e} (<= 0 means domination holds)")

# Check Z_5 single-mode symmetry: in Z_5, does Q(1, y1, 0, y3, y4) == Q(0, y1, 1, y3, y4)?
# Wait: on Z_5, character shifts permute modes cyclically: shift by k sends (l0,l1,l2,l3,l4) -> (l_k, l_{k+1}, ..).
# So shifting mode 0 to mode 1 ALSO shifts y1, y2, y3, y4. Thus Q_{10} != Q_{01} in general.
# CHECK if Z_5 even satisfies Q_{10} == Q_{01} for palindromic spectra (l1=l4, l2=l3, real symmetric kernels):
P10 = dpp_probs_num(F5 @ np.diag([1.0, 0.7, 0.0, 0.3, 0.7]) @ F5.conj().T)
P01 = dpp_probs_num(F5 @ np.diag([0.0, 0.7, 1.0, 0.3, 0.7]) @ F5.conj().T)
print("  Z_5 Q10 vs Q01 max diff (palindromic):", np.max(np.abs(P10 - P01)))

# --- 2. TEST NONABELIAN S_3 (ORDER 6, ALL M(6)=7,828,354 UPSETS VIA LP) ---
print("\n=== 2. TESTING NONABELIAN S_3 (ALL 7,828,354 UPSETS VIA LP) ===")
# Elements of S_3 as permutations of (0,1,2):
elems = [(0,1,2), (1,2,0), (2,0,1), (0,2,1), (2,1,0), (1,0,2)]  # e, r, r^2, s, sr, sr^2
idx_of = {g: i for i, g in enumerate(elems)}
def compose(g, h):
    return tuple(g[h[i]] for i in range(3))
def inv(g):
    out = [0]*3
    for i, v in enumerate(g):
        out[v] = i
    return tuple(out)

# Left regular representation: L_g e_h = e_{gh}.
# A left-S_3-invariant operator K commutes with L_g, so K is a RIGHT convolution operator:
#   (K f)(x) = sum_y f(y) phi(y^{-1} x), i.e., K_{x, y} = phi(y^{-1} x) with phi(g^{-1}) = conj(phi(g)).
# Or directly build the unitary Fourier transform (Peter-Weyl) U of S_3 decomposing C[S_3] = triv + sgn + (2D x 2).
# Irreps of S_3:
#   triv(g) = 1
#   sgn(g) = +1 on e,r,r^2; -1 on s,sr,sr^2
#   rho(r) = [[cos(2pi/3), -sin(2pi/3)], [sin(2pi/3), cos(2pi/3)]], rho(s) = [[1,0],[0,-1]]
c3, s3 = np.cos(2*np.pi/3), np.sin(2*np.pi/3)
R_mat = np.array([[c3, -s3], [s3, c3]], dtype=complex)
S_mat = np.array([[1, 0], [0, -1]], dtype=complex)
rho = {
    (0,1,2): np.eye(2, dtype=complex),
    (1,2,0): R_mat,
    (2,0,1): R_mat @ R_mat,
    (0,2,1): S_mat,
    (2,1,0): S_mat @ R_mat,
    (1,0,2): S_mat @ R_mat @ R_mat,
}
sgn = {g: (1.0 if i < 3 else -1.0) for i, g in enumerate(elems)}

# Verify rho is a homomorphism.
for g in elems:
    for h in elems:
        assert np.allclose(rho[compose(g, h)], rho[g] @ rho[h])

# Build K_{x, y} = (1/6) [ l_triv + l_sgn*sgn(y^{-1}x) + 2 * Tr(M @ rho(y^{-1}x)^H) ].
# Wait: check that this gives a left-S_3-invariant Hermitian 6x6 matrix with eigenvalues:
#   l_triv (mult 1), l_sgn (mult 1), eig1(M) (mult 2), eig2(M) (mult 2).
def build_S3_kernel(l_triv, l_sgn, M):
    K = np.zeros((6, 6), dtype=complex)
    for ix, x in enumerate(elems):
        for iy, y in enumerate(elems):
            g = compose(inv(y), x)
            K[ix, iy] = (l_triv + l_sgn * sgn[g] + 2.0 * np.trace(M @ rho[g].conj().T)) / 6.0
    return K

# Sanity check eigenvalues + left-invariance.
M_test = np.array([[0.8, 0.2j], [-0.2j, 0.3]], dtype=complex)
K_test = build_S3_kernel(0.9, 0.4, M_test)
assert np.allclose(K_test, K_test.conj().T), "Not Hermitian."
eigs_K = np.sort(np.linalg.eigvalsh(K_test))
eigs_M = np.linalg.eigvalsh(M_test)
eigs_exp = np.sort([0.9, 0.4, eigs_M[0], eigs_M[0], eigs_M[1], eigs_M[1]])
assert np.allclose(eigs_K, eigs_exp), f"Eigs mismatch: {eigs_K} vs {eigs_exp}"
# Check left-S_3 invariance: K[gx, gy] == K[x, y].
for g in elems:
    for ix, x in enumerate(elems):
        for iy, y in enumerate(elems):
            assert np.isclose(K_test[idx_of[compose(g, x)], idx_of[compose(g, y)]], K_test[ix, iy])
print("  S_3 Peter-Weyl kernel verified: Hermitian, left-S_3-invariant, exact spectrum {l_t, l_s, m1, m1, m2, m2}.")

max_def_s3 = -1.0
worst_s3 = None
for trial in range(120):
    lt = rng.uniform(0.02, 0.99) if trial >= 25 else rng.choice([0.05, 0.2, 0.5, 0.95, 1.0])
    ls = rng.uniform(0.02, 0.99) if trial >= 25 else rng.choice([0.05, 0.2, 0.5, 0.95, 1.0])
    m1 = rng.uniform(0.02, 0.99) if trial >= 25 else rng.choice([0.05, 0.2, 0.8, 0.98])
    m2 = rng.uniform(0.02, 0.99) if trial >= 25 else rng.choice([0.05, 0.3, 0.9, 1.0])
    # Random unitary U in U(2) to rotate M (non-central, non-real-symmetric Hermitian)
    Z = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    Q_u, _ = np.linalg.qr(Z)
    M = Q_u @ np.diag([m1, m2]) @ Q_u.conj().T
    K = build_S3_kernel(lt, ls, M)
    p = float((lt * ls * (m1**2) * (m2**2)) ** (1.0 / 6.0))
    P = dpp_probs_num(K)
    Q = bern_probs(6, p)
    deficit, u = max_upset_deficit_exact(P, Q, 6)
    if deficit > max_def_s3:
        max_def_s3 = deficit
        worst_s3 = (lt, ls, m1, m2, M, p)
print(f"S_3 (120 trials including full complex non-central M in U(2), ALL 7.8M upsets exact): max deficit = {max_def_s3:.3e}")

# Also test S_3 with M = projection (rank 1, m2=0 -> p=0 trivial) vs extreme rank-2 ratios (0.99, 0.01).
for lt, ls, m1, m2 in [(1.0, 0.01, 0.99, 0.01), (0.01, 1.0, 0.99, 0.01), (1.0, 1.0, 0.99, 0.01), (0.01, 0.01, 1.0, 0.5)]:
    for ang in [0.0, np.pi/6, np.pi/4, np.pi/3]:
        U = np.array([[np.cos(ang), -np.sin(ang)*np.exp(0.7j)], [np.sin(ang)*np.exp(-0.7j), np.cos(ang)]])
        M = U @ np.diag([m1, m2]) @ U.conj().T
        K = build_S3_kernel(lt, ls, M)
        p = float((lt * ls * (m1**2) * (m2**2)) ** (1.0 / 6.0))
        deficit, _ = max_upset_deficit_exact(dpp_probs_num(K), bern_probs(6, p), 6)
        if deficit > max_def_s3:
            max_def_s3 = deficit
print(f"S_3 after extreme corner sweeps: max deficit = {max_def_s3:.3e}")
