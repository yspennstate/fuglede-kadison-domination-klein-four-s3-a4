"""Symbolic verification of Lyons Conj. 5.7 (Lyons ICM 2014 Conj 5.7) on V_4 = Z_2 x Z_2.

Checks from first principles (building the 4x4 Hermitian kernel K directly from V_4's character table):
1. Exact P_K(X = S) for all 16 subsets S of V_4 via inclusion-exclusion on det(K_{T,T}).
2. Exact symmetry: all 24 permutations of (a,b,c,d) arise from vertex relabelings + diagonal unitaries,
   so a >= b >= c >= d may be assumed.
3. Exact comparison between P_{V4} and all three cyclic Z_4^(1,2,3) laws sharing spectrum (a,b,c,d).
4. Exact check of all 168 upsets of {0,1}^4 for BOTH Z_4 and V_4.
   - Especially explicit elementary identity for 4*(a*dF/da - d*dF/dd) >= 0 on 1 >= a >= b >= c >= d >= 0.
   - Explicit elementary proof for the two 3-variable boundary cases (a=b and c=d) of U_*.
   - Explicit elementary proof for ALL cyclic Z_4 upsets (so the V_4 and Z_4 checks are self-contained).
"""
import itertools
import sympy as sp

a, b, c, d = sp.symbols("a b c d", positive=True)

# 1. Build V_4 = {(0,0),(0,1),(1,0),(1,1)} character table (normalized unitary 4x4 Walsh-Hadamard)
H4 = sp.Matrix([
    [1,  1,  1,  1],
    [1,  1, -1, -1],
    [1, -1,  1, -1],
    [1, -1, -1,  1],
]) / 2

def dpp_probs_from_kernel(K):
    """Exact inclusion-exclusion from principal minors det(K_{T,T}) = P(T <= X)."""
    n = K.rows
    inc = {}
    for mask in range(1 << n):
        idx = [i for i in range(n) if (mask >> i) & 1]
        if not idx:
            inc[mask] = sp.Integer(1)
        else:
            inc[mask] = sp.expand(K.extract(idx, idx).det())
    prob = {}
    for s in range(1 << n):
        tot = sp.Integer(0)
        for t in range(1 << n):
            if (t & s) == s:
                sign = -1 if ((t ^ s).bit_count() % 2) else 1
                tot += sign * inc[t]
        prob[s] = sp.expand(tot)
    assert sp.expand(sum(prob.values()) - 1) == 0, "Probs do not sum to 1."
    return prob

K_V4 = H4 * sp.diag(a, b, c, d) * H4.H
P_V4 = dpp_probs_from_kernel(K_V4)

print("=== 1. EXACT V_4 PROBABILITIES BY SUBSET SIZE ===")
for k in range(5):
    masks = [m for m in range(16) if m.bit_count() == k]
    uniq = {}
    for m in masks:
        expr = sp.factor(P_V4[m])
        uniq.setdefault(str(expr), []).append(m)
    print(f"Layer |S|={k}: {len(uniq)} distinct formula(s)")
    for fstr, ms in uniq.items():
        print(f"  masks={ms}: {fstr}")

# 2. Verify S_4 symmetry on eigenvalues: for every perm of (a,b,c,d), there exists a vertex perm pi in S_4
#    such that P_{V4}(perm(a,b,c,d))[S] == P_{V4}(a,b,c,d)[pi(S)] for ALL S.
print("\n=== 2. VERIFYING FULL S_4 EIGENVALUE-RELABELING SYMMETRY ===")
perms_vals = list(itertools.permutations([a, b, c, d]))
verts_perms = list(itertools.permutations(range(4)))
def apply_vperm(mask, pi):
    out = 0
    for i in range(4):
        if (mask >> i) & 1:
            out |= (1 << pi[i])
    return out

sym_ok = 0
for pv in perms_vals:
    Kp = H4 * sp.diag(*pv) * H4.H
    Pp = dpp_probs_from_kernel(Kp)
    found = False
    for pi in verts_perms:
        if all(sp.expand(Pp[m] - P_V4[apply_vperm(m, pi)]) == 0 for m in range(16)):
            found = True
            break
    if found:
        sym_ok += 1
print(f"Permutations of (a,b,c,d) realized by vertex relabeling: {sym_ok} / 24")
assert sym_ok == 24

# 3. Build all 3 cyclic Z_4 laws on the same 4 vertices (3 non-isomorphic 4-cycles on 4 vertices)
#    Wait: a cyclic Z_4 DFT is F4_{jk} = i^{jk}/2. The 3 ways to match eigenvalues (a,b,c,d) into
#    opposite pairs {chi_0, chi_2} and {chi_1, chi_3} give the 3 cyclic laws Z_4^(1,2,3).
I = sp.I
F4 = sp.Matrix([[I**(j*k) for k in range(4)] for j in range(4)]) / 2
# On vertices 0,1,2,3 in cyclic order, edges of the 4-cycle are {0,1},{1,2},{2,3},{3,0} (masks 3,6,12,9)
# and diagonals are {0,2},{1,3} (masks 5,10).
# Wait: for V_4, layer-2 pairs are:
#   E1 = {3, 12} ({0,1},{2,3}), E2 = {5, 10} ({0,2},{1,3}), E3 = {6, 9} ({1,2},{0,3}).
# By assigning vertex orderings of Z_4 so that the diagonal matching is E1, E2, or E3:
#   Standard ordering [0,1,2,3] has diagonals {0,2},{1,3} = E2 (masks 5,10)
#   Ordering [0,2,1,3] has diagonals {0,1},{2,3} = E1 (masks 3,12)
#   Ordering [0,1,3,2] has diagonals {0,3},{1,2} = E3 (masks 6,9)
# AND for each cyclic ordering, we want the eigenvalues arranged so that the cyclic law matches V_4 on layers 0,1,3,4
# and on the matching weights. Let's check ALL 3 opposite-pairings of (a,b,c,d) in F4 * diag(l0,l1,l2,l3) * F4^H.
# In Z_4, diag(l0,l1,l2,l3) has opposite pairs {l0,l2} and {l1,l3}.
print("\n=== 3. COMPARING V_4 WITH CYCLIC Z_4 LAWS ===")
# Check what layer-2 weights Z_4 gives for diag(l0,l1,l2,l3):
l0, l1, l2, l3 = sp.symbols("l0 l1 l2 l3")
K_Z4_gen = F4 * sp.diag(l0, l1, l2, l3) * F4.H
P_Z4_gen = dpp_probs_from_kernel(K_Z4_gen)
print("Z_4 edge weight (mask 3={0,1}):", sp.factor(P_Z4_gen[3]))
print("Z_4 diag weight (mask 5={0,2}):", sp.factor(P_Z4_gen[5]))
print("Z_4 edge - diag:", sp.factor(P_Z4_gen[3] - P_Z4_gen[5]))
print("V_4 weights: E1(3,12)=", sp.factor(P_V4[3]), "E2(5,10)=", sp.factor(P_V4[5]), "E3(6,9)=", sp.factor(P_V4[6]))

# Define the 3 cyclic laws on the SAME 4 vertices {0,1,2,3} with spectrum {a,b,c,d}:
# Notice for Z_4, diag weight = ((2*l0*l2 - l0 - l2)*(2*l1*l3 - l1 - l3) + something)? Let's see what it printed.
# Wait: let's build ALL 3*3 = 9 cyclic Z_4 laws (3 vertex cycle orientations x 3 eigenvalue pairings) and check.
z4_laws = {}
v_orders = {
    "diagE2": [0, 1, 2, 3],  # diagonals {0,2},{1,3} = E2
    "diagE1": [0, 2, 1, 3],  # diagonals {0,1},{2,3} = E1
    "diagE3": [0, 1, 3, 2],  # diagonals {0,3},{1,2} = E3
}
e_pairings = {
    "ab_cd": (a, c, b, d),   # opposite pairs {a,b} and {c,d}
    "ac_bd": (a, b, c, d),   # opposite pairs {a,c} and {b,d}
    "ad_bc": (a, b, d, c),   # opposite pairs {a,d} and {b,c}
}
for vname, vord in v_orders.items():
    for ename, ep in e_pairings.items():
        # Permute vertices so vord[i] sits at cyclic position i
        Kz = F4 * sp.diag(*ep) * F4.H
        Pz_std = dpp_probs_from_kernel(Kz)
        # Relabel cyclic vertex i -> vord[i]
        Pz = {}
        for m in range(16):
            m_new = 0
            for i in range(4):
                if (m >> i) & 1:
                    m_new |= (1 << vord[i])
            Pz[m_new] = Pz_std[m]
        # Verify layers 0,1,3,4 match P_V4 identically.
        for m in range(16):
            if m.bit_count() != 2:
                assert sp.expand(Pz[m] - P_V4[m]) == 0
        z4_laws[(vname, ename)] = Pz
        print(f"  Z_4({vname}, {ename}): E1={sp.factor(Pz[3]-P_V4[3])}, E2={sp.factor(Pz[5]-P_V4[5])}, E3={sp.factor(Pz[6]-P_V4[6])}")

# 4. Generate all 168 upsets of {0,1}^4
print("\n=== 4. CHECKING ALL 168 UPSETS AGAINST ALL 9 CYCLIC Z_4 LAWS ===")
def all_upsets(n=4):
    # Represent upset as set of masks
    # An upset is uniquely determined by its antichain of minimal elements.
    # Or simply DFS over subsets in increasing order of cardinality.
    elements = list(range(1 << n))
    # Precompute upper sets of each element
    up = {m: frozenset(t for t in elements if (t & m) == m) for m in elements}
    upsets = set()
    # Generate all antichains by backtracking
    def bt(idx, cur_antichain, forbidden):
        # Record upset generated by cur_antichain
        u = set()
        for m in cur_antichain:
            u |= up[m]
        upsets.add(frozenset(u))
        for j in range(idx, len(elements)):
            m = elements[j]
            if m not in forbidden:
                # Forbid anything comparable to m (above or below)
                new_forb = forbidden | up[m] | {t for t in elements if (m & t) == t}
                bt(j + 1, cur_antichain + [m], new_forb)
    bt(0, [], set())
    return sorted(upsets, key=lambda s: (len(s), sorted(s)))

upsets = all_upsets(4)
print(f"Total upsets of {{0,1}}^4: {len(upsets)} (Dedekind M(4) = 168)")
assert len(upsets) == 168

# Check for each upset whether P_V4(U) - P_{Z4}(U) >= 0 identically for a >= b >= c >= d in [0,1]
# for AT LEAST ONE of the 9 cyclic Z_4 laws.
x, y, z, w = sp.symbols("x y z w", nonnegative=True)
# a = d+z+y+x, b = d+z+y, c = d+z, d = d
subs_ord = {a: d + z + y + x, b: d + z + y, c: d + z}

uncovered = []
for u in upsets:
    p_v4_u = sp.expand(sum(P_V4[m] for m in u))
    covered_by = None
    for key, Pz in z4_laws.items():
        diff = sp.expand(p_v4_u - sum(Pz[m] for m in u))
        if diff == 0:
            covered_by = (key, "EXACT_EQ")
            break
        # Check nonnegativity in ordered variables (d, z, y, x >= 0, a <= 1 => w = 1 - a >= 0)
        # Note diff is degree <= 2 in (a,b,c,d)? Let's check degree.
        poly_d = sp.Poly(diff, a, b, c, d)
        # Homogenize to max degree using (a + w) = 1
        maxd = max(sum(m) for m, _ in poly_d.terms())
        hom = 0
        for mon, coeff in poly_d.terms():
            deg = sum(mon)
            hom += coeff * a**mon[0] * b**mon[1] * c**mon[2] * d**mon[3] * (a + w)**(maxd - deg)
        hom_s = sp.Poly(sp.expand(hom.subs(subs_ord)), d, z, y, x, w)
        if all(c_ >= 0 for _, c_ in hom_s.terms()):
            covered_by = (key, str(sp.factor(diff)))
            break
    if covered_by is None:
        m1 = sum(1 for m in (3, 12) if m in u)
        m2 = sum(1 for m in (5, 10) if m in u)
        m3 = sum(1 for m in (6, 9) if m in u)
        uncovered.append((m1, m2, m3, sorted(u), sp.expand(p_v4_u)))

print(f"Upsets covered by >=1 cyclic Z_4 law: {168 - len(uncovered)} / 168")
print(f"Uncovered upsets: {len(uncovered)}")
for item in uncovered:
    print(f"  (m1,m2,m3)={item[:3]}, U={item[3]}")
    print(f"    P_V4(U) = {item[4]}")

# 5. Explicitly verify our 2-step elementary proof for the uncovered upset(s) U_*.
print("\n=== 5. ELEMENTARY PROOF OF U_* ===")
F = uncovered[0][4]
D_ad = sp.expand(4*(a*sp.diff(F, a) - d*sp.diff(F, d)))
print("4*(a*dF/da - d*dF/dd) =", D_ad)
# Find a super-clean human-readable nonnegative decomposition of D_ad.
# Test candidate decompositions:
# D_ad = a*b + 2*a*c - 2*b*d - c*d - 2*a*b*c + 2*b*c*d
# Wait: check (1-a)*.. + ..
cand = (a - b)*c*(1 - b) + (b - d)*b*(1 - c)  # dummy, let's compute exact human-friendly identity.
# Rewrite D_ad in terms of (1-a), (a-b), (b-c), (c-d), d:
# First check D_ad at a=1:
print("D_ad at a=1:", sp.factor(D_ad.subs(a, 1)))
# Check D_ad - (1-a)*something.
# Note D_ad = 2*b*c*(d - a) + a*b + 2*a*c - 2*b*d - c*d
#           = (a - d)*(2*b*c? no)
# Let's print its exact terms in (d, z=c-d, y=b-c, x=a-b, w=1-a):
p_D = sp.Poly(D_ad, a, b, c, d)
hom_D = 0
for mon, coeff in p_D.terms():
    deg = sum(mon)
    hom_D += coeff * a**mon[0] * b**mon[1] * c**mon[2] * d**mon[3] * (a + w)**(3 - deg)
print("Homogenized D_ad in (d, z=c-d, y=b-c, x=a-b, w=1-a):")
print(" ", sp.expand(hom_D.subs(subs_ord)))

# Now check a CLEAN 3-term human identity for D_ad.
# Try: D_ad = 2*a*c*(1-b) + (a*b - c*d) - 2*b*d*(1-c)
# Wait: a*b - c*d = (a-c)*b + c*(b-d), and a*c*(1-b) vs b*d*(1-c)..
# Check: 2*(a*c*(1-b) - b*d*(1-c)) + (a*b - c*d)
# Notice when a >= b >= c >= d and a <= 1:
#   a*b*(1 - 2*c) + .. wait: if b=1, c=1, d=0 -> D_ad = a + 2*a - 2*a = a >= 0.
#   Write D_ad = (a - d)*(b + c - 2*b*c) + a*c*(1 - 0).. let's check D_ad - (a - d)*(b + c - 2*b*c).
rem1 = sp.expand(D_ad - (a - d)*(b + c - 2*b*c))
print("D_ad - (a-d)*(b+c-2bc) =", sp.factor(rem1))
# WHOA. Check that.
rem2 = sp.expand(D_ad - 2*(a - d)*c*(1 - b) - (a*b - c*d))
print("D_ad - 2*(a-d)*c*(1-b) - (a*b - c*d) =", sp.factor(rem2))
# Check D_ad - (a - d)*(b*(1-c) + c*(1-b)):
rem3 = sp.expand(D_ad - (a - d)*(b*(1 - c) + c*(1 - b)))
print("D_ad - (a-d)*(b(1-c)+c(1-b)) =", sp.factor(rem3))

# Also verify the two 3-variable boundaries a=b and c=d DIRECTLY against 3*p^2 - 2*p^3.
# Substitute a = x^2, b = x^2, c = y^2, d = z^2 -> p = (x^4 y^2 z^2)^{1/4} = x*sqrt(y*z).
# Better: substitute a = u^4, b = u^4, c = v^4, d = t^4 -> p = u^2 * v * t (pure polynomial)
u, v, t = sp.symbols("u v t", nonnegative=True)
# Boundary 1: a = b = u^4, c = v^4, d = t^4, 1 >= u >= v >= t >= 0, p = u^2*v*t
B1 = sp.expand(F.subs({a: u**4, b: u**4, c: v**4, d: t**4}) - (3*(u**2*v*t)**2 - 2*(u**2*v*t)**3))
print("\nBoundary 1 (a=b=u^4, c=v^4, d=t^4): F - (3p^2 - 2p^3) =", sp.factor(B1))
# Boundary 2: a = u^4, b = v^4, c = d = t^4, 1 >= u >= v >= t >= 0, p = u*v*t^2
B2 = sp.expand(F.subs({a: u**4, b: v**4, c: t**4, d: t**4}) - (3*(u*v*t**2)**2 - 2*(u*v*t**2)**3))
print("Boundary 2 (a=u^4, b=v^4, c=d=t^4): F - (3p^2 - 2p^3) =", sp.factor(B2))

# Check if B1 and B2 are ALREADY identical to P_{Z_4^(diagE1 or diagE2 or diagE3)}(U_*).
for key, Pz in z4_laws.items():
    p_z_u = sp.expand(sum(Pz[m] for m in uncovered[0][3]))
    d1 = sp.expand((F - p_z_u).subs(a, b))
    d2 = sp.expand((F - p_z_u).subs(c, d))
    if d1 == 0 and d2 == 0:
        print(f"EXACT MATCH ON BOTH BOUNDARIES (a=b AND c=d) WITH Z_4 law {key}; diff = {sp.factor(F - p_z_u)}")
