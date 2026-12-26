"""Checks for the paper "Six maximal supergravities with compact gauge groups in three to eight dimensions have no
de Sitter critical points".  Parts 1 to 6 are for SO(8) in four dimensions, parts 7 and 8 for the other dimensions.
The contractions in Section 8 of the paper have their own program, verify_contractions.py.

Floating point unless a line says "exact". The proof in the paper does not depend on this program.
Python 3 with numpy. Usage:  python3 verify.py [SEED]
Every line that begins with RESULT ends with ok or FAIL. The exit code is 1 if one of them says FAIL.

Conventions (Sections 3 and 4 of the paper)
  basis of the 56:  (x^{AB}, y_{AB}), A < B, for SL(8) inside E7(7);   X[M] is the matrix of the generator X_M
  V = (1/672) (X_MN^R X_PQ^S M^MP M^NQ M_RS + 7 X_MN^Q X_PQ^N M^MP),   g = 1
  a point of E7(7)/SU(8):  k exp(D) SU(8), with k in SU(8) and D = diag(y_1..y_8), sum y = 0
  the electric tensor theta has the weights 2 y_i, the magnetic one xi the weights -2 y_i (D is -H in the paper)
  metric: |D|^2 = sum y_i^2 on the diagonal matrices, which is the canonical normalisation for M_Planck = 1
"""
import itertools as it, math, sys, time
import numpy as np

START = time.time()
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 2026)
failed = []


def result(name, good, info=""):
    print("RESULT %-84s %s %s" % (name, "ok  " if good else "FAIL", info), flush=True)
    if not good:
        failed.append(name)


# ---------------------------------------------------------------- 1. e7(7) in the 56
pairs = list(it.combinations(range(8), 2)); index = {p: i for i, p in enumerate(pairs)}; ONE = np.eye(8)


def perm_sign(p):
    return (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))


def sl8(L):
    """The 56 x 56 matrix of an 8 x 8 matrix L of sl(8)."""
    R = np.zeros((28, 28))
    for i, (a, b) in enumerate(pairs):
        for j, (c, d) in enumerate(pairs):
            R[i, j] = L[a, c] * (b == d) - L[a, d] * (b == c) + L[b, d] * (a == c) - L[b, c] * (a == d)
    Z = np.zeros((56, 56)); Z[:28, :28] = R; Z[28:, 28:] = -R.T
    return Z


def four_form(I, s, t):
    """The generator s e_I + t e_J of the 70 of SL(8), J = complement of I."""
    J = tuple(k for k in range(8) if k not in I); sign = perm_sign(I + J)

    def block(Q):
        B = np.zeros((28, 28))
        for ab in it.combinations(Q, 2):
            cd = tuple(k for k in Q if k not in ab); B[index[ab], index[cd]] = perm_sign(ab + cd)
        return B
    Z = np.zeros((56, 56)); Z[28:, :28] = s * block(I) + t * block(J); Z[:28, 28:] = sign * (s * block(J) + t * block(I))
    return Z


def unit(a, b, s):
    L = np.zeros((8, 8)); L[a, b] = 1; L[b, a] = s
    return L


SETS = [(0,) + q for q in it.combinations(range(1, 8), 3)]                     # the 35 sets I that contain the first index
COMP = [tuple(k for k in range(8) if k not in I) for I in SETS]
turn = [four_form(I, 1, -perm_sign(I + J)) for I, J in zip(SETS, COMP)]         # E - E^T for the root alpha_I
boost = [four_form(I, 1, perm_sign(I + J)) for I, J in zip(SETS, COMP)]         # E + E^T
compact = turn + [sl8(unit(a, b, -1)) for a, b in pairs]
cartan = [np.diag(ONE[a] - ONE[a + 1]) for a in range(7)]
noncompact = boost + [sl8(unit(a, b, 1)) for a, b in pairs] + [sl8(c) for c in cartan]
gens = np.array(compact + noncompact); basis = np.linalg.qr(gens.reshape(133, -1).T)[0]
boosts = np.linalg.qr(np.array(noncompact).reshape(70, -1).T)[0].T.reshape(70, 56, 56) * math.sqrt(12)   # orthonormal, Tr g^2 = 12
OMEGA = np.block([[np.zeros((28, 28)), np.eye(28)], [-np.eye(28), np.zeros((28, 28))]])


def outside(Z):
    v = Z.ravel(); return np.abs(v - basis @ (basis.T @ v)).max()


def exp_compact(A):
    w, v = np.linalg.eigh(1j * A); return ((v * np.exp(-1j * w)) @ v.conj().T).real


print("1. The Lie algebra e7(7)")
mix = [np.tensordot(rng.normal(size=133), gens, 1) for _ in range(12)]
result("133 independent generators, closed under commutators", np.linalg.matrix_rank(gens.reshape(133, -1)) == 133 and
       max(outside(a @ b - b @ a) for a in mix for b in mix) < 1e-10)
result("symplectic; 63 antisymmetric and 70 symmetric generators", max(np.abs(OMEGA @ g + g.T @ OMEGA).max() for g in gens) < 1e-12 and
       max(np.abs(g + g.T).max() for g in compact) == 0 and max(np.abs(g - g.T).max() for g in noncompact) == 0)


# ---------------------------------------------------------------- 2. embedding tensor and potential
def tensor(theta, xi):
    """X_M for theta in the 36' (electric) and xi in the 36 (magnetic)."""
    X = np.zeros((56, 56, 56))
    for i, (a, b) in enumerate(pairs):
        L = np.zeros((8, 8)); L[a] += theta[b]; L[b] -= theta[a]; X[i] = sl8(L)
        L = np.zeros((8, 8)); L[:, a] += xi[b]; L[:, b] -= xi[a]; X[28 + i] = sl8(L)
    return X


def act(L, X):
    """L^(-1) acting on the embedding tensor, L in E7(7)."""
    return (-OMEGA @ L.T @ OMEGA) @ (L.T @ X.reshape(56, -1)).reshape(56, 56, 56) @ L


def dual(X):
    return (X + 7 * X.transpose(0, 2, 1)) / 672


def potential(X):
    return (X * dual(X)).sum()


def size(X):                                                                     # the scale for errors: both terms of V with their absolute values
    return ((X * X).sum() + 7 * abs((X * X.transpose(0, 2, 1)).sum())) / 672


def gradient(X):
    """All 70 derivatives of V in canonical fields."""
    W = dual(X); A = X.reshape(56, -1) @ W.reshape(56, -1).T + (X.transpose(0, 2, 1) @ W - W @ X.transpose(0, 2, 1)).sum(0)
    return 2 * np.tensordot(boosts, A, 2)


def diag56(y):
    d = np.array([y[a] + y[b] for a, b in pairs]); return np.r_[d, -d]


def V0(x):                                                                       # 2 sum m^2 - (sum m)^2 with m = exp(x)
    m = np.exp(x); return 2 * (m * m).sum(-1) - m.sum(-1) ** 2


def traceless(scale=1.0):
    y = rng.normal(size=8); y -= y.mean(); return scale * y / np.linalg.norm(y)


print("2. The embedding tensor of SO(8)_c and the potential")
electric, magnetic = tensor(ONE, 0 * ONE), tensor(0 * ONE, ONE)
so8 = lambda w: math.cos(w) * electric + math.sin(w) * magnetic
X = so8(0.7); low = np.einsum("mqn,qp->mnp", X, OMEGA); sym = sum(low.transpose(p) for p in it.permutations(range(3)))
result("linear constraint: X_M in e7, X_(MNP) = 0, traces zero", max(outside(x) for x in X) < 1e-12 and np.abs(sym).max() < 1e-12 and
       np.abs(np.einsum("mmn->n", X)).max() < 1e-12)
bad = max(np.abs(X[M] @ X[N] - X[N] @ X[M] - np.tensordot(X[M][:, N], X, 1)).max() for M in range(0, 56, 5) for N in range(1, 56, 6))
result("quadratic constraint: the X_M close, 28 independent antisymmetric matrices", bad < 1e-12 and np.abs(X + X.transpose(0, 2, 1)).max() < 1e-12
       and np.linalg.matrix_rank(X.reshape(56, -1), tol=1e-9) == 28)
err = max(abs(potential(act(np.diag(np.exp(diag56(y))), electric)) / (V0(2 * y) / 8) - 1) for y in [traceless(s) for s in (.3, .6, 1, 1.5)])
result("diagonal slice, c = 0: V = (1/8)(2 Tr M^2 - (Tr M)^2)", err < 1e-9, "%.1e" % err)
eps = 1e-3; masses = []
for _ in range(8):
    g = np.tensordot(rng.normal(size=70), boosts, 1); g *= math.sqrt(12 / (g * g).sum()); w, v = np.linalg.eigh(g); w0 = rng.uniform(0, 1.6)
    f = [potential(act((v * np.exp(e * w)) @ v.T, so8(w0))) for e in (-eps, 0, eps)]; masses.append((f[0] - 2 * f[1] + f[2]) / eps ** 2 * (-3 / f[1]))
result("SO(8) point: V = -6, gradient 0, m^2 L^2 = -2 (normalisation of the fields)", abs(potential(so8(.4)) + 6) < 1e-12 and
       np.abs(gradient(so8(.4))).max() < 1e-12 and np.abs(np.array(masses) + 2).max() < 1e-4, "%.6f" % masses[0])


def printed(f1, f2, w):
    """The potential of the G2-invariant sector as printed in arXiv:1209.0760, equations (11) to (13)."""
    r = math.hypot(f1, f2); q = math.exp(4 * r); den = 64 * math.exp(14 * r)
    A = (1 + q) ** 3 / (den * r ** 4) * (4 * (1 + q) ** 2 * (1 - 5 * q + q * q) * (f1 ** 4 + f2 ** 4) + (f1 * f2) ** 2 * (1 + 4 * q - 106 * q ** 2 + 4 * q ** 3 + q ** 4))
    f = lambda a, b: (q - 1) ** 5 * a ** 3 / (den * r ** 7) * (4 * (1 + 5 * q + q * q) * a ** 4 + 7 * (1 + 6 * q + q * q) * (a * b) ** 2 + 7 * (1 + q) ** 2 * b ** 4)
    return A - math.cos(2 * w) * f(f1, f2) - math.sin(2 * w) * f(f2, f1)


g1 = np.diag(diag56(np.array([7.] + [-1.] * 7) / 2)); found = None                               # Tr g1^2 = 12 x 14
lines = [SETS.index((0,) + tuple(sorted(q))) for q in ((1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 7), (5, 6, 1), (6, 7, 2), (7, 1, 3))]
for signs in it.product((1, -1), repeat=7):                                                     # the signs for which g1, g2 generate SL(2)
    g2 = sum(e * boost[i] for e, i in zip(signs, lines)); g2 = g2 * math.sqrt(168 / (g2 * g2).sum()); u = g1 @ g2 - g2 @ g1; z = u @ g2 - g2 @ u
    if np.abs(z - (z * g1).sum() / 168 * g1).max() < 1e-9:
        found = g2; break
tests = [(rng.uniform(-.8, .8), rng.uniform(-.8, .8), w) for w in (0, .2, math.pi / 8, .7, 1.3)]; errs = []
for e1, e2, e3 in it.product((1, -1), repeat=3) if found is not None else []:                  # sign conventions of the two fields and of the angle
    worst = 0
    for f1, f2, w in tests:
        v, q = np.linalg.eigh(f1 * g1 + f2 * found); worst = max(worst, abs(potential(act((q * np.exp(v)) @ q.T, so8(w))) - printed(e1 * f1, e2 * f2, e3 * w)))
    errs.append(worst)
errs.sort(); result("G2 sector: V agrees with the printed potential of arXiv:1209.0760", bool(errs) and errs[0] < 1e-9 and errs[-1] > 1e-3,
                    "%.1e, wrong sign conventions %.1e" % ((errs[0], errs[-1]) if errs else (9, 9)))

# ---------------------------------------------------------------- 3. roots, weights, frames: exact integers
print("3. Roots, weights and the 72 frames (exact, integers)")
I8 = np.eye(8, dtype=int)
alpha4 = np.array([[2 if k in I else -2 for k in range(8)] for I in SETS])                   # 4 alpha_I
roots4 = np.array([4 * (I8[a] - I8[b]) for a in range(8) for b in range(8) if a != b] + list(alpha4) + list(-alpha4))
long4 = 8 * I8 - 1                                                                            # 4 (2 eps_i)
frames4 = [long4, -long4]
for a in alpha4:
    r = long4 - np.outer(long4 @ a // 16, a); frames4 += [r, -r]                              # reflection of the frame in alpha_I
frames4 = np.array(frames4)                                                                   # order: 0+, 0-, I+, I-, ...
pairing = np.einsum("rk,jik->rji", roots4, frames4) // 16
patterns = {}
for r in range(126):
    for j in range(72):
        key = tuple(sorted(pairing[r, j])); patterns[key] = patterns.get(key, 0) + 1
rootset = {tuple(r) for r in roots4}
result("126 roots; 72 x 8 = 576 different weights of norm^2 7/2", len(rootset) == 126 and len({tuple(w) for w in frames4.reshape(-1, 8)}) == 576
       and set((frames4 ** 2).sum(2).ravel()) == {56})
result("half the difference of two weights of a frame is a root", all(tuple((f[a] - f[b]) // 2) in rootset for f in frames4 for a in range(8) for b in range(8) if a != b))
result("theta.mu is (2,-2,0^6) or (1^4,-1^4) for all 126 x 72 pairs", patterns == {(-2,) + (0,) * 6 + (2,): 4032, (-1,) * 4 + (1,) * 4: 5040}, str(sorted(patterns.values())))
weights56 = np.array([4 * (I8[a] + I8[b]) - 1 for a, b in pairs])
result("sum of (lambda.H)^2 over the 56 weights is 12 |H|^2", np.array_equal(2 * weights56.T @ weights56, 16 * 12 * I8 - 24))


def frame_test(h, r):
    """Smallest value over the 72 frames of sum_i (theta.mu_i - 1) m_i (2 m_i - T), m_i = 2^(4 mu_i.h), integer h."""
    ex = frames4 @ h; worst = None
    for j in range(72):
        lo = int(ex[j].min()); m = [1 << (int(e) - lo) for e in ex[j]]; T = sum(m)
        Y = sum((int(p) - 1) * q * (2 * q - T) for p, q in zip(pairing[r, j], m)); worst = Y if worst is None else min(worst, Y)
    return worst


count = bad = other = 0
for t in range(1200):
    R = (1, 2, 3, 6)[t % 4]; h = rng.integers(-R, R + 1, size=8); h[0] -= h.sum()
    if t % 5 == 0:
        h[2] += h[3] - h[1]; h[3] = h[1]                                                       # a wall: two equal entries
    values = roots4 @ h; best = np.flatnonzero(values == values.max())
    for r in best[:3]:
        count += 72; bad += frame_test(h, r) <= 0
    if t < 300 and len(best) < 126:
        other += frame_test(h, rng.choice(np.flatnonzero(values < values.max()))) <= 0
result("frame inequality for a maximal root: no failure", bad == 0, "%d cases" % count)
result("control: with a root that is not maximal it does fail", other > 0, "%d of 300 points" % other)

# The direction Y of Section 4.5, called C here. The indices 0..7 of the paper are the places 0..7 here.
C = np.array([-29, 15, 7, 4, 2, 1, 0, 0]); simple4 = np.array([4 * (I8[i] - I8[i + 1]) for i in range(1, 7)] + [[-2] * 4 + [2] * 4])
cart = simple4 @ simple4.T // 16; inverse = np.rint(2 * np.linalg.inv(cart)).astype(int)                 # 2 x the inverse Cartan matrix
result("seven simple roots of E7: Cartan matrix, determinant 2, every root of one sign", np.array_equal(cart @ inverse, 2 * np.eye(7, dtype=int)) and round(np.linalg.det(cart)) == 2
       and all((c >= 0).all() or (c <= 0).all() for c in (roots4 @ simple4.T // 16) @ inverse))
top = []; low = []; okay = True
for f in frames4:
    good = [i for i in range(8) if ((((f[i] - f) @ simple4.T // 16) @ inverse) >= 0).all()]                # f[i] - f[l] is a sum of simple roots for every l
    okay &= len(good) == 1; i = good[0]; rate = f @ C // 4; top.append(f[i]); low.append((rate[i], max(rate[i] + rate[l] for l in range(8) if l != i)))
top = np.array(top); low = np.array(low)
result("each frame has one largest entry in the closed chamber", okay)
result("C: |C|^2 = 1136; rate r_1 >= 30 and r_1 + r_i <= 58 in all 72 frames", C.sum() == 0 and C @ C == 1136 and low[:, 0].min() == 30 and low[:, 1].max() == 58,
       "r_1 = 30 in %d frames" % (low[:, 0] == 30).sum())
seven = [0] + [2 + 2 * SETS.index(J) for J in ((0, 2, 3, 4), (0, 3, 4, 5), (0, 4, 5, 6), (0, 4, 5, 7), (0, 5, 6, 7))]      # complements of 1567, 1267, 1237, 1236, 1234
seven = np.array(seven + [seven[-1] + 1]); share = np.array([92, 64, 83, 68, 68, 83, 110])
result("the method gives no more: a mean of seven largest weights is 30 C / |C|^2", set(seven) == set(np.flatnonzero(low[:, 0] == 30)) and share.sum() == 568 and
       np.array_equal(1136 * (share @ top[seven]), 568 * 30 * 4 * C))

# ---------------------------------------------------------------- 4. the lemma
print("4. The mixture lemma")
Fv = []
for n in [np.eye(56)] + [np.eye(56) + k + k @ k for k in turn]:                                # exp((pi/2) k), since k^3 = -k
    Fv += [act(n.T, electric).ravel(), act(n.T, magnetic).ravel()]
Fv = np.array(Fv) / np.linalg.norm(electric); NORM = np.linalg.norm(electric)
err = np.abs(Fv @ Fv.T - np.eye(72)).max(); result("the 72 frame vectors are orthonormal", err < 1e-12, "%.1e" % err)


def random_k():
    return exp_compact(np.tensordot(rng.normal(size=63) * rng.choice([.3, 1.]), np.array(compact), 1))


def special_k():
    a, b = rng.integers(35, size=2); s, t = rng.choice([math.pi / 2, 1e-3, .05, .7], size=2)
    return exp_compact(s * turn[a]) @ exp_compact(t * turn[b])


def point(k, w, y, theta0=None):
    """Potential and gradient at k exp(D) from the 56 alone, and the same V from the lemma."""
    S = act(k, so8(w) if theta0 is None else theta0); a = Fv @ S.ravel() / NORM; rest = np.abs(S.ravel() - NORM * (a @ Fv)).max()
    X = act(np.diag(np.exp(diag56(y))), S); r = np.argmax(roots4 @ y); d = diag56(roots4[r] / 4.0)
    dX = X * (d[:, None, None] + d[None, None, :] - d[None, :, None])                          # derivative along y + t theta
    x = np.einsum("jik,k->ji", frames4 / 4.0, y)
    return dict(V=potential(X), half=(dX * dual(X)).sum(), size=size(X), rest=rest, p=a * a, lemma=(a * a) @ V0(x) / 8, X=X, x=x, theta=roots4[r] / 4.0, r=r, y=y)


ANGLES = (0, .2, math.pi / 8, math.pi / 4, 1.1, 2.0); sample = []
for t in range(72):
    w = ANGLES[t % 6]
    if t < 36:
        k, y = random_k(), traceless((.3, 1, 3, 6, 10, 14)[t // 6])
    else:
        k = special_k(); y = np.round(1.2 * rng.normal(size=8)); y[t % 8] = y[(t + 1) % 8]; y -= y.mean()
        y *= rng.choice([1, 5, 10, 14]) / max(np.linalg.norm(y), 1e-9)
    sample.append(point(k, w, y))
result("k^-1 Theta_0 lies in the span of the 72 vectors; weights p_j sum to 1", max(s["rest"] for s in sample) < 1e-12 and
       max(abs(s["p"].sum() - 1) for s in sample) < 1e-12, "%d points" % len(sample))
err = max(abs(s["V"] - s["lemma"]) / s["size"] for s in sample); result("V = (1/8) sum p_j V_j, against the 56", err < 1e-12, "%.1e" % err)

# ---------------------------------------------------------------- 5. the theorem without the lemma
print("5. The theorem, from the 56 alone")
s = sample[3]; f = [potential(act(np.diag(np.exp(e * diag56(s["theta"]))), s["X"])) for e in (-1e-5, 1e-5)]
result("derivative along theta against finite differences", abs((f[1] - f[0]) / 4e-5 - s["half"]) / s["size"] < 1e-8)
def chamber_direction(y):
    """The image of C under the Weyl element that takes the chamber of Section 4.5 to a chamber containing y."""
    S = simple4 / 4.0; used = []; v = y.copy()
    while (S @ v).min() < -1e-12:
        i = (S @ v).argmin(); v = v - (S[i] @ v) * S[i]; used.append(i)
    c = C.astype(float)
    for i in reversed(used):
        c = c - (S[i] @ c) * S[i]
    return c


def right_side(s):
    """(1/8) sum p_j Y_j, a sum of positive numbers: what (1/2) d_theta V - V has to be."""
    m = np.exp(s["x"]); return s["p"] @ ((pairing[s["r"]] - 1) * m * (2 * m - m.sum(1, keepdims=True))).sum(1) / 8


margins = np.array([(s["half"] - s["V"]) / s["size"] for s in sample]); rounding = max(abs(s["half"] - s["V"] - right_side(s)) / s["size"] for s in sample); clear = (margins > 100 * rounding).sum()
positive = [s for s in sample if s["V"] > 1e-9 * s["size"]]
result("(1/2) d_theta V > V at every point", margins.min() > -10 * rounding and clear >= 60,
       "%d points, V > 0 at %d; clear of rounding at %d" % (len(sample), len(positive), clear))
print("       smallest margin %.1e, largest rounding error %.1e, both relative to the size of the terms of V at the point" % (margins.min(), rounding))
margins, errs = [], []
for s in sample:
    c = chamber_direction(s["y"]); d = diag56(c); dX = s["X"] * (d[:, None, None] + d[None, None, :] - d[None, :, None]); m = np.exp(s["x"]); rate = np.einsum("jik,k->ji", frames4 / 4.0, c)
    left = ((dX * dual(s["X"])).sum() - 30 * s["V"]) / s["size"]; right = s["p"] @ ((rate - 30) * m * (2 * m - m.sum(1, keepdims=True))).sum(1) / 8 / s["size"]; margins.append(left); errs.append(abs(left - right))
rounding = max(errs); clear = (np.array(margins) > 100 * rounding).sum()
result("(1/2) d_C V > 30 V at every point", min(margins) > -10 * rounding and clear >= 60, "%d points; clear of rounding at %d" % (len(sample), clear))
print("       smallest margin %.1e, largest rounding error %.1e, relative as before" % (min(margins), rounding))
ratio = min(np.linalg.norm(gradient(s["X"])) / s["V"] for s in positive)
result("|grad V| > (15/sqrt(71)) V = 1.7801 V where V > 0, all 70 derivatives", ratio > 15 / math.sqrt(71), "smallest ratio seen %.3f" % ratio)
b = rng.normal(size=2); three = [seven[0], seven[3], seven[5]]; q = Fv @ act(exp_compact(b[0] * turn[(three[1] - 2) // 2] + b[1] * turn[(three[2] - 2) // 2]), electric).ravel() / NORM
y = 3 * np.array([-34., 12, 10, 8, 5, 3, 1, -5]); far = 0                                           # deep in the chamber: t_1 > ... > t_7, t_4+...+t_7 > 0
assert (simple4 @ y).min() > 0
for j in three:
    X = act(np.diag(np.exp(diag56(y))), np.where(np.abs(Fv[j]) < 1e-9, 0, Fv[j]).reshape(56, 56, 56)); far = far + X / np.linalg.norm(X)
ratio = np.linalg.norm(gradient(far)) / potential(far)
result("c = 0: three frames have free weights p_j, and |grad V|/V tends to sqrt(6)", abs((q[three] ** 2).sum() - 1) < 1e-12 and abs(ratio - math.sqrt(6)) < 1e-3, "%.6f" % ratio)
ratio = 9e9
for _ in range(20000):
    x = 2 * traceless(rng.uniform(.2, 6)); v = V0(x)
    if v > 0:
        m = np.exp(x); q = 4 * m * (2 * m - m.sum()); ratio = min(ratio, math.sqrt((q * q).sum() - q.sum() ** 2 / 8) / v)
y = traceless(3.); m = np.exp(2 * y); q = 4 * m * (2 * m - m.sum()); X = act(np.diag(np.exp(diag56(y))), electric)
err = abs(np.linalg.norm(8 * gradient(X)) / math.sqrt((q * q).sum() - q.sum() ** 2 / 8) - 1)
result("diagonal slice, c = 0: |grad V| > sqrt(14) V where V > 0", ratio > math.sqrt(14) and err < 1e-9, "smallest ratio seen %.4f" % ratio)

# ---------------------------------------------------------------- 6. controls: here the statements must fail
print("6. Controls")


def check_ds(name, theta, share):
    X = tensor(np.diag(theta), 0 * ONE); part = ((Fv @ X.ravel()) ** 2).sum() / (X * X).sum()
    result("control: %s has a critical point with V > 0, outside the 72" % name, potential(X) > .1 and np.abs(gradient(X)).max() < 1e-10 and abs(part - share) < 1e-12,
           "V = %.4f, share in the 72: %.4f" % (potential(X), part))


check_ds("SO(4,4)", [1.] * 4 + [-1.] * 4, 0)
a = 3 ** (-3 / 8); check_ds("SO(5,3)", [a] * 5 + [-3 * a] * 3, 1 / 16)
wrong = max(abs((s["lemma"] - 2 * s["p"][s["p"].argmax()] * V0(s["x"])[s["p"].argmax()] / 8) - s["V"]) / s["size"] for s in sample)
result("control: one p_j with the wrong sign breaks the lemma", wrong > 1e-2, "%.2f" % wrong)
broken = 0
for _ in range(3000):
    y = traceless(8.); S = rng.normal(size=72); p = S * S / (S @ S); p[rng.integers(72)] *= -1; m = np.exp(np.einsum("jik,k->ji", frames4 / 4.0, y))
    r = np.argmax(roots4 @ y); broken += p @ ((pairing[r] - 1) * m * (2 * m - m.sum(1, keepdims=True))).sum(1) <= 0
result("control: one p_j with the wrong sign breaks the inequality", broken > 0, "at %d of 3000 points" % broken)
y = np.array([5., 5, 5, -23, 8, 0, 0, 0]) / 2; I = SETS.index((0, 1, 2, 3)); b = math.asin(math.sqrt(.0295)); s = point(exp_compact(b * turn[I]), 0., y)
d = diag56(y); dX = s["X"] * (d[:, None, None] + d[None, None, :] - d[None, :, None]); radial = 2 * (dX * dual(s["X"])).sum()
result("control: 'V grows along the ray wherever V > 0' is false (Section 11)", s["V"] > 0 and radial < 0 and s["half"] > s["V"],
       "V = %.4g, radial derivative %.4g, along theta %.4g" % (s["V"], radial, 2 * s["half"]))

# ---------------------------------------------------------------- 7. dimensions 5, 6, 7, 8
print("7. Dimensions 5, 6, 7 and 8 (frames and directions exact)")


def frames_and_direction(name, gram, scale, simple, frames, C, bound, square, largest):
    """The conditions of Proposition 4 for all frames and the whole closed chamber.  Scalar product = gram / scale, all entries are
    integers.  bound = kappa * scale, square = |C|^2, largest = the largest r_1 + r_i that is expected, times scale."""
    gram, simple, frames, C = (np.array(a) for a in (gram, simple, frames, C)); cartan_ = simple @ gram @ simple.T
    det = round(np.linalg.det(cartan_ / scale)); inverse_ = np.rint(det * np.linalg.inv(cartan_ / scale)).astype(int)
    good = np.array_equal(cartan_ @ inverse_, det * scale * np.eye(len(simple), dtype=int)) and C @ gram @ C == square * scale
    flat = frames.reshape(-1, frames.shape[2]); norm = {int(v @ gram @ v) for v in flat}; keys = {tuple((v @ gram).tolist()) for v in flat}; low, sums = [], []
    for f in frames:
        tops = [i for i in range(len(f)) if (((f[i] - f) @ gram @ simple.T @ inverse_) >= 0).all()]; good &= len(tops) == 1; rate = f @ gram @ C; i = tops[0]
        low.append(rate[i]); sums.append(max(rate[i] + rate[l] for l in range(len(f)) if l != i))
    good &= len(norm) == 1 and len(keys) == len(flat) and min(low) == bound and max(sums) == largest and largest < 2 * bound
    result(name, good, "%d frames, |C|^2 = %d, constant %.4f" % (len(frames), square, 2 * bound / scale / math.sqrt(square)))


u = np.eye(7, dtype=int)                                                                       # D = 5: coordinates e_1..e_6 and w/2
g5 = 6 * np.diag([1] * 6 + [0]) - np.pad(np.ones((6, 6), int), ((0, 1), (0, 1))) + 3 * np.outer(u[6], u[6]); tri = list(it.combinations(range(6), 3))
f5 = [[2 * u[i] for i in range(6)]] + [[u[c] + u[d] + 2 * u[6], u[c] + u[d] - 2 * u[6]] + [-u[c] - u[d] - 2 * u[k] for k in range(6) if k not in (c, d)] for c, d in it.combinations(range(6), 2)]
f5 += [[u[6] - u[list(I)].sum(0) + 2 * u[i] if i in I else -u[6] + u[list(I)].sum(0) + 2 * u[i] for i in range(6)] for I in tri]
frames_and_direction("D = 5, SO(6)", g5, 6, [u[i] - u[i + 1] for i in range(5)] + [u[3] + u[4] + u[5] + u[6]], f5, [19, 4, -2, -5, -8, -8, 54], 38 * 6, 1992, 70 * 6)
u = np.eye(5, dtype=int); odd = [N for r in (1, 3, 5) for N in it.combinations(range(5), r)]   # D = 6: twice the weights
sg = [np.array([-1 if i in N else 1 for i in range(5)]) for N in odd]
frames_and_direction("D = 6, SO(5)", np.eye(5, dtype=int), 4, [2 * (u[i] - u[i + 1]) for i in range(4)] + [2 * (u[3] + u[4])], [[e - 4 * e[i] * u[i] for i in range(5)] for e in sg],
                     [22, 10, 6, 2, 2], 46, 157, 76)
frames_and_direction("D = 7, SO(5)", 5 * u - 1, 5, [u[i] - u[i + 1] for i in range(4)], [[2 * u[i] for i in range(5)]], [4, -1, -1, -1, -1], 40, 20, 30)
u = np.eye(3, dtype=int); frames_and_direction("D = 8, SO(3), the factor SL(3) alone (with SL(2): sqrt(32/3 + 2) = 3.5590)", 3 * u - 1, 3, [u[0] - u[1], u[1] - u[2]], [[2 * u[i] for i in range(3)]], [2, -1, -1], 12, 6, 6)

lam = np.array([-1., -1, -1, -1, -1, -1, 3, 3]) / 4; grade = diag56(lam); keep = np.flatnonzero(np.abs(grade - .5) < 1e-9)          # E6 in E7: what commutes with lam; the 27 in the 56
K6 = [g[np.ix_(keep, keep)] for g in compact if np.abs(g * (grade[:, None] - grade[None, :])).max() < 1e-9]; flatK = np.array(K6).reshape(len(K6), -1)
result("D = 5: 36 generators of USp(8) on the 27, orthogonal, six pairs each", len(keep) == 27 and len(K6) == 36 and np.abs(flatK @ flatK.T - 12 * np.eye(36)).max() < 1e-12)
worst = 0
for t in range(20):
    k = exp_compact(np.tensordot(rng.normal(size=36) * (1, .3)[t % 2], np.array(K6), 1)); S = k.T @ K6[0] @ k; a_ = flatK @ S.ravel() / 12            # any generator is an image of Theta_0
    y = traceless(1.) * rng.choice([.3, 1, 3, 6]); y -= (y @ lam) / (lam @ lam) * lam; h = diag56(y)[keep]; T = np.exp(h)[:, None] * S * np.exp(h)[None, :]
    Q5 = (T * T).sum() - 36 * ((flatK @ T.ravel() / 12) ** 2).sum(); mean = 0
    for c_, g in zip(a_, K6):
        i, j = np.nonzero(np.triu(np.abs(g) > .5)); m = np.exp(h[i] + h[j]); mean += c_ * c_ * (2 * (m * m).sum() - m.sum() ** 2)
    worst = max(worst, abs(a_ @ a_ - 1), abs(Q5 - mean) / (T * T).sum())
result("D = 5: S lies in the 36, and Q = sum p_j V_j on the 27 x 27 matrices", worst < 1e-11, "%.1e" % worst)

# ---------------------------------------------------------------- 8. three dimensions, exact integers
print("8. Three dimensions, SO(8) x SO(8) (exact, integers)")
vec = [s_ * 4 * np.eye(8, dtype=int)[i] for i in range(8) for s_ in (1, -1)]                    # twice the lattice vectors of norm^2 4
for q in it.combinations(range(8), 4):
    for e in it.product((2, -2), repeat=4):
        v = np.zeros(8, int); v[list(q)] = e; vec.append(v)
for e in it.product((1, -1), repeat=8):
    for i in range(8):
        v = np.array(e); v[i] *= 3
        if v.sum() % 4 == 0:
            vec.append(v)
vec = np.array(vec); left = np.ones(len(vec), bool); classes = []
for i in range(len(vec)):
    if left[i]:
        d = vec - vec[i]; half_ = d // 2; same = (d % 2 == 0).all(1) & (((half_ % 2 == 0).all(1)) | ((half_ % 2 == 1).all(1))) & (half_.sum(1) % 4 == 0)
        classes.append(vec[same]); left &= ~same
good = len(vec) == 2160 and len(classes) == 135; pairs8 = []
for c_ in classes:
    lead = np.array([v for v in c_ if tuple(v) > tuple(-v)]); good &= len(c_) == 16 and len(lead) == 8 and np.array_equal(lead @ lead.T, 16 * np.eye(8, dtype=int)); pairs8.append(lead)
result("2160 vectors of norm^2 4 in 135 classes, each of 8 orthogonal pairs", good)
bad = 0; pairs8 = np.array(pairs8)
for t in range(60):
    h = 2 * rng.integers(-2 - t % 3, 3 + t % 3, size=8); h[7] += 0 if h.sum() % 4 == 0 else 2; h[1] = h[0] if t % 4 == 0 else h[1]
    lead = vec[np.argmax(vec @ h)]; ex = pairs8 @ h // 2; rate = pairs8 @ lead // 4                # exponents mu(H), products mu.lambda
    for j in range(135):
        E = int(np.abs(ex[j]).max()); cs = [(1 << (E + int(e))) + (1 << (E - int(e))) for e in ex[j]]; sn = [(1 << (E + int(e))) - (1 << (E - int(e))) for e in ex[j]]; T = sum(cs)
        W4 = sum((4 * c_ - 2 * T) * s_ * int(r_) for c_, s_, r_ in zip(cs, sn, rate[j])) - 4 * (2 * sum(c_ * c_ for c_ in cs) - T * T - (64 << (2 * E)))
        bad += W4 <= 14 * 4 * (4 << (2 * E))                                                         # d V_j - 4 V_j > 56, as in the proof
result("d_lambda V_j - 4 V_j > 56 in every class", bad == 0, "%d cases" % (60 * 135))

print("RESULT %s (%d failures), %.0f s" % ("ALL CHECKS PASSED" if not failed else "FAILED: " + "; ".join(failed), len(failed), time.time() - START))
sys.exit(1 if failed else 0)
