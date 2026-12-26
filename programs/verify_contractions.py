"""Checks for Section 8 (contractions in four dimensions, gauge groups [SO(p) x SO(r)] x| N) of the paper "Six maximal
supergravities with compact gauge groups in three to eight dimensions have no de Sitter critical points".

Floating point unless a line says "exact". The proof in the paper does not depend on this program.
Python 3 with numpy. Usage:  python3 verify_contractions.py [SEED]
Every line that begins with RESULT ends with ok or FAIL. The exit code is 1 if one of them says FAIL.

Conventions (Sections 4 and 8 of the paper)
  basis of the 56:  (x^{AB}, y_{AB}), A < B, for SL(8) inside E7(7);   X[M] is the matrix of the generator X_M
  V = (1/672) (X_MN^R X_PQ^S M^MP M^NQ M_RS + 7 X_MN^Q X_PQ^N M^MP)
  rho(M, X):  the group element exp(M) acts on the embedding tensor X, such that a diagonal theta has the weights 2 eps_a
              and a diagonal xi the weights -2 eps_a (this is the natural action after the Cartan involution)
  metric: |H|^2 = sum H_i^2 on the diagonal matrices, which is the canonical normalisation for M_Planck = 1
  The places 1..8 of the paper are the places 0..7 here.
"""
import itertools as it, math, sys, time
import numpy as np

START = time.time()
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 2026)
failed = []


def result(name, good, info=""):
    print("RESULT %-92s %s %s" % (name, "ok  " if good else "FAIL", info), flush=True)
    if not good:
        failed.append(name)


# ---------------------------------------------------------------- 1. e7(7) in the 56
pairs = list(it.combinations(range(8), 2)); index = {p: i for i, p in enumerate(pairs)}; I8 = np.eye(8, dtype=int)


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


def rest(I):
    return tuple(k for k in range(8) if k not in I)


def root_vector(I):
    """E_I, the root vector of alpha_I = sum of eps_i over the four places of I."""
    Q = rest(I); sign = perm_sign(Q + I)

    def block(S):
        B = np.zeros((28, 28))
        for ab in it.combinations(S, 2):
            cd = tuple(k for k in S if k not in ab); B[index[ab], index[cd]] = perm_sign(ab + cd)
        return B
    Z = np.zeros((56, 56)); Z[28:, :28] = block(Q); Z[:28, 28:] = sign * block(I)
    return Z


def matrix_unit(a, b):
    L = np.zeros((8, 8)); L[a, b] = 1
    return L


def diag56(y):
    d = np.array([y[a] + y[b] for a, b in pairs]); return np.r_[d, -d]


FOUR = list(it.combinations(range(8), 4))
roots = [("e", a, b) for a in range(8) for b in range(8) if a != b] + [("I",) + I for I in FOUR]
E = {r: sl8(matrix_unit(*r[1:])) if r[0] == "e" else root_vector(r[1:]) for r in roots}
root4 = {r: 4 * (I8[r[1]] - I8[r[2]]) if r[0] == "e" else 4 * I8[list(r[1:])].sum(0) - 2 for r in roots}      # 4 x the root, a traceless integer vector
half = [r for r in roots if (r[1] < r[2] if r[0] == "e" else 0 in r)]                                       # one of each pair +-root
compact = np.array([E[r] - E[r].T for r in half])
cartan = [np.diag(diag56(v)) for v in np.linalg.qr(np.eye(8) - 1 / 8)[0].T[:7]]
boosts = np.array([(E[r] + E[r].T) / math.sqrt(2) for r in half] + cartan)                                   # orthonormal in canonical fields: Tr g^2 = 12
basis = np.linalg.qr(np.concatenate([compact, boosts]).reshape(133, -1).T)[0]
OMEGA = np.block([[np.zeros((28, 28)), np.eye(28)], [-np.eye(28), np.zeros((28, 28))]])


def outside(Z):
    v = Z.ravel(); return np.abs(v - basis @ (basis.T @ v)).max()


def expm(M):
    n = max(0, int(math.ceil(math.log2(max(np.abs(M).sum(1).max(), 1e-30)))) + 3); A = M / 2 ** n; R = np.eye(len(M)); P = R
    for k in range(1, 15):
        P = P @ A / k; R = R + P
    for _ in range(n):
        R = R @ R
    return R


print("1. The Lie algebra e7(7)")
mix = [np.tensordot(rng.normal(size=63), compact, 1) + np.tensordot(rng.normal(size=70), boosts, 1) for _ in range(8)]
result("133 independent generators, closed under commutators, symplectic", np.linalg.matrix_rank(np.concatenate([compact, boosts]).reshape(133, -1)) == 133 and
       max(outside(a @ b - b @ a) for a in mix for b in mix) < 1e-10 and max(np.abs(OMEGA @ a + a.T @ OMEGA).max() for a in mix) < 1e-12)
gram = np.einsum("aij,bij->ab", boosts, boosts); H0 = rng.normal(size=8); H0 -= H0.mean(); D0 = np.diag(diag56(H0))
result("the 70 boosts are orthonormal; every E_r has the weight r", np.abs(gram - 12 * np.eye(70)).max() < 1e-12 and
       max(np.abs(D0 @ E[r] - E[r] @ D0 - (root4[r] @ H0) / 4 * E[r]).max() for r in roots) < 1e-12)


# ---------------------------------------------------------------- 2. embedding tensor and potential
def tensor(theta, xi):
    """The embedding tensor of the symmetric matrices theta and xi; vectors are read as diagonal matrices."""
    theta, xi = [np.diag(np.array(t, float)) if np.ndim(t) == 1 else t for t in (theta, xi)]
    X = np.zeros((56, 56, 56))
    for i, (a, b) in enumerate(pairs):
        L = np.zeros((8, 8)); L[a] += theta[b]; L[b] -= theta[a]; X[i] = sl8(L)
        L = np.zeros((8, 8)); L[:, a] += xi[b]; L[:, b] -= xi[a]; X[28 + i] = sl8(L)
    return X


def act(L, X):
    return (-OMEGA @ L.T @ OMEGA) @ (L.T @ X.reshape(56, -1)).reshape(56, 56, 56) @ L


def rho(M, X):
    return act(expm(M).T, X)


def scale(H, X):
    """exp(H) for a diagonal H."""
    return act(np.diag(np.exp(diag56(H))), X)


def dual(X):
    return (X + 7 * X.transpose(0, 2, 1)) / 672


def V8(X):
    """8 V."""
    return 8 * (X * dual(X)).sum()


def size(X):
    """8 |X|^2 in the norm of the paper: the sum of the squares of the components."""
    return (X * X).sum() / UNIT


def gradient(X):
    """The 70 derivatives of 8 V in canonical fields."""
    W = dual(X); A = X.reshape(56, -1) @ W.reshape(56, -1).T + (X.transpose(0, 2, 1) @ W - W @ X.transpose(0, 2, 1)).sum(0)
    return 16 * np.tensordot(boosts, A, 2)


def along(Y, X):
    """Half of the derivative of 8 V in the direction of the diagonal matrix Y."""
    return .5 * gradient(X) @ (np.tensordot(boosts, np.diag(diag56(Y)), 2) / 12)


def hessian(X, e=1e-4):
    rows = []
    for g in boosts:
        w, v = np.linalg.eigh(g); step = [act((v * np.exp(s * w)) @ v.T, X) for s in (e, -e)]; rows.append((gradient(step[0]) - gradient(step[1])) / (2 * e))
    rows = np.array(rows); return (rows + rows.T) / 2


def square(m):
    """[m] = 2 sum m^2 - (sum m)^2."""
    m = np.asarray(m, float); return 2 * (m * m).sum() - m.sum() ** 2


def ranks(p, r, m=1., n=1.):
    a = np.zeros(8); b = np.zeros(8); a[:p] = m; b[8 - r:] = n
    return a, b


def closes(X):
    """The largest violation of the quadratic constraint, on a sample of index pairs."""
    return max(np.abs(X[M] @ X[N] - X[N] @ X[M] - np.tensordot(X[M][:, N], X, 1)).max() for M in range(0, 56, 5) for N in range(1, 56, 6))


UNIT = (tensor(I8[0], 0 * I8[0]) ** 2).sum()
print("2. The embedding tensor and the potential")
low = np.einsum("mqn,qp->mnp", tensor(*ranks(4, 3, .7, 1.3)), OMEGA); sym = sum(low.transpose(p) for p in it.permutations(range(3)))
result("linear constraint, and quadratic constraint for theta xi = 0", np.abs(sym).max() < 1e-12 and max(closes(tensor(*ranks(p, 8 - p, .7, 1.3))) for p in range(4, 9)) < 1e-12)
t = np.exp(rng.normal(size=8)); result("quadratic constraint for xi = c / theta", closes(tensor(t, .6 / t)) < 1e-11)
result("control: overlapping supports violate the quadratic constraint", closes(tensor([1, 1, 1, 0, 0, 0, 0, 0], [0, 0, 1, 1, 1, 0, 0, 0])) > .1)
err = max(abs(V8(tensor(a, b)) - square(a) - square(b)) for a, b in [(rng.normal(size=8), 0 * t), (0 * t, rng.normal(size=8)), ranks(5, 3, .4, 1.7)])
result("8 V = [theta] + [xi] for diagonal matrices", err < 1e-10, "%.1e" % err)
T = tensor(*ranks(5, 3)); s = [V8(scale([.3 * (i < 2) - .2 * (2 <= i < 5) for i in range(8)], T)), square(np.exp([.6, .6, -.4, -.4, -.4])) - 3]
result("sign convention: exp(H) multiplies theta_a by exp(2 H_a)", abs(s[0] - s[1]) < 1e-10)
X = rho(np.tensordot(rng.normal(size=70) * .1, boosts, 1), tensor(*ranks(5, 3, 1, .8))); g = gradient(X); k = [3, 40, 66]; h = 1e-5
fd = [(V8(act(expm(h * boosts[i]), X)) - V8(act(expm(-h * boosts[i]), X))) / (2 * h) for i in k]
result("gradient against finite differences", np.abs(g[k] - fd).max() < 1e-5 * np.abs(g).max())
S = tensor(np.ones(8), .6 * np.ones(8)); e = np.linalg.eigvalsh(hessian(S)) / abs(V8(S))
result("SO(8)_c point: gradient 0, m^2/|V| = -2/3 for all 70 scalars (known)", np.abs(gradient(S)).max() < 1e-10 and np.abs(e + 2 / 3).max() < 1e-5)
a, b = ranks(5, 3, 1.1, .7); Z = act(OMEGA, tensor(a, b)); result("the element i sigma_2 x 1 of K exchanges theta and xi up to one common sign each", min(
    np.abs(Z - s1 * tensor(b, s2 * a)).max() for s1 in (1, -1) for s2 in (1, -1)) < 1e-12)

# ---------------------------------------------------------------- 3. frames and their parts of highest grade: exact integers
print("3. The 72 frames, their parts of highest grade, and the direction (exact, integers)")
long4 = 8 * I8 - 1; sets = [I for I in FOUR if 0 in I]; frames4 = [long4, -long4]                            # 4 x weight; order 0+, 0-, I+, I-, ...
for I in sets:
    a = root4[("I",) + I]; f = long4 - np.outer(long4 @ a // 16, a); frames4 += [f, -f]
frames4 = np.array(frames4); all4 = np.array([root4[r] for r in roots])
result("576 different long weights in 72 frames", len({tuple(w) for w in frames4.reshape(-1, 8)}) == 576)


def tops(h):
    """For every frame: the grades (times 4) and the entries of highest grade."""
    g = frames4 @ np.array(h); c = g.max(1); return c, [np.flatnonzero(g[j] == c[j]) for j in range(72)]


FULL = {(p, 8 - p): np.array([8 - p] * p + [-p] * (8 - p)) for p in (8, 7, 6, 5, 4)}
sizes = {}
for (p, r), h in FULL.items():
    c, F = tops(h); g0 = 8 * r                                                                         # 4 x the grade 2r of theta
    sizes[p, r] = sorted({len(F[j]) for j in range(72) if c[j] == g0}); assert c.min() == g0 and len(F[0]) == p and (r == 0 or len(F[1]) == r)
result("p + r = 8: the frames of lowest top grade have 8 / 7 / 6 / 4, 5 / 4 entries of this grade", list(sizes.values()) == [[8], [7], [6], [4, 5], [4]], str(sizes))


def generic(p, r, order):
    """An integer h that is largest exactly on the places 1..p, smallest exactly on the last r places, with no other coincidence.
    order = 1: theta has the lower or equal grade;  order = -1: xi has."""
    while True:
        x, y = rng.integers(1, 60, size=2); q = 8 - p - r
        if r == 0:
            y = 200
        mid = rng.integers(-y + 1, x, size=q)
        if r == 0:
            mid[0] = -(p * x + mid[1:].sum())
        else:
            mid[0] = r * y - p * x - mid[1:].sum()
        h = np.array([x] * p + list(mid) + [-y] * r)
        if len(set(mid)) == q and mid.max() < x and (r == 0 or mid.min() > -y) and (r == 0 or (y - x) * order >= 0) and np.count_nonzero(all4 @ h == 0) == p * (p - 1) + r * (r - 1):
            return h


SMALL = {(p, r): generic(p, r, -1 if (p, r) == (2, 1) else 1) for p in range(1, 8) for r in range(0, p + 1) if p + r < 8}
good = all(len(tops(h)[1][0]) == p and (r == 0 or len(tops(h)[1][1]) == r) for (p, r), h in SMALL.items())
result("p + r < 8: a generic h exists for all %d pairs p >= r" % len(SMALL), good and len(SMALL) == 19)
result("p, r <= 2, p + r < 8: at most two entries of highest grade in every frame", all(max(map(len, tops(h)[1])) <= 2 for (p, r), h in SMALL.items() if p <= 2))
C2 = 2 * np.array([15, 7, 4, 2, 1, 0, 0, -29])                                                          # 2 Y of Section 4.5, places 1..7, 0
simple4 = np.array([4 * (I8[i] - I8[i + 1]) for i in range(6)] + [[-2] * 3 + [2] * 4 + [-2]])


def direction(v):
    """The image of 2 Y in the Weyl chamber that contains v."""
    v = np.array(v); y = C2.copy(); steps = []
    while True:
        s = simple4 @ v; i = int(np.argmin(s))
        if s[i] >= 0:
            break
        q = simple4[i]; v = v - (v @ q) * q / 16 if v.dtype.kind == "f" else v - (v @ q) * q // 16; steps.append(q)
    for q in reversed(steps):
        y = y - (y @ q) * q // 16
    return y


bad = count = 0
for h in list(FULL.values()) + list(SMALL.values()):
    c, F = tops(h)
    for _ in range(12):
        H = rng.integers(-400, 401, size=8); H[7] -= H.sum(); v = 2 * (H + 10 ** 7 * h)
        if (all4 @ v == 0).any():
            continue
        y = direction(v); ex = frames4 @ v; low = frames4 @ H; rate = frames4 @ y                      # rate = 8 x the rate for Y
        count += 72
        for j in range(72):
            i = int(np.argmax(ex[j])); others = [l for l in F[j] if l != i]
            bad += not (i in F[j] and low[j][i] == low[j][F[j]].max() and rate[j][i] >= 240 and all(rate[j][i] + rate[j][l] <= 464 for l in others))
result("direction Y: in every frame r_1 >= 30 and r_1 + r_i <= 58 on the part of highest grade", bad == 0 and count > 15000, "%d cases" % count)
Y5 = np.array([2, 1, 1, 1, 1, -2, -2, -2]); c, F = tops(FULL[5, 3]); rate = frames4 @ Y5 // 4; bad = out = 0
for j in range(72):
    if c[j] == 24 and j != 0:
        out += 1; continue                                                                             # grade 6 consists of theta alone
    f = F[j]; bad += not (rate[j][f[0]] >= 4 and all(rate[j][f[0]] + rate[j][l] <= 8 for l in f[1:]))
result("(5,3), Y = (2,1^4;-2^3): r_1 >= 4 and r_1 + r_i <= 8 in the 67 frames that occur", bad == 0 and out == 5)

# ---------------------------------------------------------------- 4. the lemma
print("4. The lemma: 8 V = sum a_j^2 [m_j] over the entries of highest grade")
w56 = np.array([4 * (I8[a] + I8[b]) - 1 for a, b in pairs]); w56 = np.concatenate([w56, -w56])
code = (np.arange(8) * 0 + 64) ** np.arange(8, dtype=np.int64)
key = lambda w: ((w + 24) * code).sum(-1)
where = key(w56[:, None, None, :] - w56[None, :, None, :] + w56[None, None, :, :]).ravel()
names, ident = np.unique(where, return_inverse=True); slot = np.searchsorted(names, key(frames4))
result("every long weight occurs in the tensor", np.array_equal(names[slot], key(frames4)))


def entries(X):
    """Squares of the 576 components along the long weights, and the rest."""
    s = np.bincount(ident.ravel(), (X * X).ravel(), len(names)) / UNIT; x = s[slot]; return x, s.sum() - x.sum()


def random_in(select, amount, twist=False):
    M = np.zeros((56, 56))
    for r in roots:
        if select(r):
            M += rng.normal() * amount * (E[r] - E[r].T if twist else E[r])
    return M


worst = {"part": 0., "equal": 0., "V": 0.}; margin = {True: 9e9, False: 9e9}; slopes = []
cases = [(k, h) for k, h in list(FULL.items()) + list(SMALL.items()) for _ in range(4 if k in FULL else 2)]
for (p, r), h in cases:
    c = rng.choice([.5, 1, 2.]); a, b = ranks(p, r, 1, c); amount = rng.choice([.1, .3]); X = tensor(a, c * a if p == 8 else b)      # p = 8: SO(8)_c
    X = rho(random_in(lambda q: root4[q] @ h > 0, amount), rho(random_in(lambda q: root4[q] @ h == 0, .5, True), X))
    x, short = entries(X); c, F = tops(h); total = size(X); inside = sum(x[j][F[j]].sum() for j in range(72))
    worst["part"] = max(worst["part"], abs(total - inside) / total); worst["equal"] = max(worst["equal"], max(np.ptp(x[j][F[j]]) for j in range(72)) / total)
    H = rng.normal(size=8) * rng.choice([.1, .5, 1.]); H -= H.mean(); Z = scale(H, X); m = np.exp(frames4 @ H / 4); v = V8(Z)
    worst["V"] = max(worst["V"], abs(v - sum(x[j][F[j][0]] * square(m[j][F[j]]) for j in range(72))) / size(Z))
    y = direction(H + 1e6 * h) / 2; margin[p > 2] = min(margin[p > 2], (along(y, Z) - 30 * v) / size(Z))
    if v > 1e-6 * size(Z):
        slopes.append(np.linalg.norm(gradient(Z)) / v)
result("only entries of highest grade, and equal ones in every frame (%d points)" % len(cases), worst["part"] < 1e-10 and worst["equal"] < 1e-10, "%.1e %.1e" % (worst["part"], worst["equal"]))
result("8 V agrees with the sum over the frames", worst["V"] < 1e-9, "%.1e" % worst["V"])
result("half the derivative along Y: > 30 V for p > 2, >= 30 V for p = 1, 2", margin[True] > 0 and margin[False] > -1e-9, "smallest difference / |Theta|^2: %.3f, %.3f" % (margin[True], margin[False]))
result("|grad V| > (15/sqrt 71) V at these points with V > 0", min(slopes) > 15 / math.sqrt(71), "%d points, smallest ratio %.3f" % (len(slopes), min(slopes)))

# ---------------------------------------------------------------- 5. the gradient at other points
print("5. The gradient at points that were not made with the lemma")
smallest = {}; number = 0
for p in range(1, 9):
    for r in range(0, min(p, 8 - p) + 1):
        for q in range(10):
            a, b = ranks(p, r, np.exp(rng.normal(size=p) * rng.choice([.3, 1.5])), np.exp(rng.normal(size=r) * .7))
            X = act(expm(np.tensordot(rng.normal(size=70) * rng.choice([.02, .1, .25]), boosts, 1)), tensor(a, b)); v = V8(X)
            if v > 1e-6 * size(X):
                number += 1; smallest[p, r] = min(smallest.get((p, r), 9.), np.linalg.norm(gradient(X)) / v)
small = min(v for (p, r), v in smallest.items() if p <= 5 and r <= 3)
result("|grad V| > (15/sqrt 71) V where V > 0, all ranks", min(smallest.values()) > 15 / math.sqrt(71), "%d points, smallest ratio %.3f" % (number, min(smallest.values())))
result("|grad V| >= (4/sqrt 5) V where V > 0, p <= 5, r <= 3", small > 4 / math.sqrt(5) - 1e-9, "smallest ratio %.3f" % small)
up = lambda q: root4[q] @ FULL[5, 3] > 0


def margin53(m, n):
    X = rho(random_in(up, rng.choice([.05, .3])), tensor(np.r_[m, 0, 0, 0], np.r_[0, 0, 0, 0, 0, n])); return (along(Y5, X) - 4 * V8(X)) / size(X)


def ordered(p):
    m = np.zeros(5); m[:p] = np.sort(np.exp(rng.normal(size=p) * .5))[::-1]; return m


some = min(margin53(ordered(p), rng.normal(size=3)) for p in (3, 4, 5) for _ in range(12))
result("theta of rank 3, 4, 5, xi with any signs: half the derivative along (2,1^4;-2^3) > 4 V", some > 0, "%.3f" % some)
flip = min(margin53(np.array([1, 1, 1, 1, -1]) * np.exp(rng.normal(size=5) * .1), rng.normal(size=3)) for _ in range(30)); result("control: with theta of signature (4,1) this fails", flip < 0, "%.3f" % flip)

# ---------------------------------------------------------------- 6. critical points
print("6. Critical points")


def show(X, name, J=None):
    v = V8(X); e = np.linalg.eigvalsh(hessian(X) if J is None else J) / abs(v); r = [round(float(x), 3) + 0. for x in e]
    print("   ", name, " m^2/|V| (multiplicity), bound -0.75:", ", ".join("%g (%d)" % (x, r.count(x)) for x in sorted(set(r)))); return e


def flat(X):
    return np.abs(gradient(X)).max() / size(X)


X = tensor(*ranks(7, 1, 1, math.sqrt(5))); e = show(X, "(7,1), SO(7)")
result("(7,1): known point with SO(7) symmetry, 8 V = -30, masses 2 (1), -4/5 (27), -2/5 (35), 0 (7)", flat(X) < 1e-12 and abs(V8(X) + 30) < 1e-9 and
       np.abs(np.sort(e) - np.sort([2.] + [-.8] * 27 + [-.4] * 35 + [0.] * 7)).max() < 1e-5)
eps3 = np.zeros((3, 3, 3))
for q in it.permutations(range(3)):
    eps3[q] = perm_sign(q)
r2, r6 = math.sqrt(.5), math.sqrt(1 / 6); sym5 = np.zeros((5, 3, 3))
for k, (a, b) in enumerate(((0, 1), (0, 2), (1, 2))):
    sym5[k, a, b] = sym5[k, b, a] = r2
sym5[3] = np.diag([r2, -r2, 0]); sym5[4] = np.diag([r6, r6, -2 * r6])
spin2 = np.array([[[np.trace(sym5[a] @ (eps3[i] @ sym5[b] - sym5[b] @ eps3[i])) for b in range(5)] for a in range(5)] for i in range(3)])
result("three spin 2 matrices: [t_1, t_2] = +- t_3, sum of squares 15", min(np.abs(spin2[0] @ spin2[1] - spin2[1] @ spin2[0] - s * spin2[2]).max() for s in (1, -1)) < 1e-12
       and abs((spin2 ** 2).sum() / 2 - 15) < 1e-12)
M = np.zeros((56, 56))
for i in range(3):
    j, k = [x for x in range(3) if x != i]
    for a, b in it.combinations(range(5), 2):
        M += spin2[i, a, b] * eps3[i, j, k] * E[("I",) + rest((a, b, 5 + j, 5 + k))]
tries = [rho(s * M, tensor(*ranks(5, 3, 1, 2))) for s in (1, -1)]; tries.sort(key=flat); X = tries[0]; e = show(X, "(5,3), SO(3)")
result("(5,3): point with SO(3) symmetry, gradient 0, 8 V = -12", flat(X) < 1e-12 and abs(V8(X) + 12) < 1e-9, "other sign convention: gradient %.2f" % flat(tries[1]))
result("(5,3): all m^2/|V| above -3/4, smallest -0.742 (5)", abs(e[0] + .742) < 1e-3 and e[4] - e[0] < 1e-4 < e[5] - e[0])
A = E["I", 3, 4, 5, 6]; a, b = np.array([1 / math.sqrt(3)] * 3 + [math.sqrt(3)] * 3 + [0, 0]), np.array([0] * 6 + [1, 3.])
X = rho(math.sqrt(8) * A, tensor(a, b)); J = hessian(X); e = show(X, "(6,2), SO(3) x SO(3)", J)
result("(6,2): point with SO(3) x SO(3) symmetry, gradient 0, 8 V = -24", flat(X) < 1e-12 and abs(V8(X) + 24) < 1e-9)
result("(6,2): smallest m^2/|V| is 1 - sqrt(11/3) = -0.915, below -3/4", abs(e[0] - 1 + math.sqrt(11 / 3)) < 1e-5)
q = 9e9
for sign in (1, -1):                                                                                   # diagonal part (2,2,2,-1,-1,-1,-3,0), axion part -3/2; the sign of the axion depends on conventions
    u = np.tensordot(boosts, np.diag(diag56([2, 2, 2, -1, -1, -1, -3, 0])) + 1.5 * sign * (A + A.T) / math.sqrt(2), 2) / 12; q = min(q, u @ J @ u / (u @ u))
result("(6,2): second derivative of 8 V along one direction, by hand -576/26.25", abs(q + 576 / 26.25) < 1e-4, "%.4f" % q)
result("control: with the axion 1.1 sqrt 8 the gradient does not vanish", flat(rho(1.1 * math.sqrt(8) * A, tensor(a, b))) > 1e-3)
for (p, r), zero in (((2, 0), 48), ((2, 2), 38)):
    X = tensor(*ranks(p, r)); e = np.linalg.eigvalsh(hessian(X)); result("(%d,%d): V = 0, gradient 0, no negative direction, %d massless scalars (known)" % (p, r, zero), abs(V8(X)) < 1e-12
                                                                       and flat(X) < 1e-12 and e[0] > -1e-4 and (np.abs(e) < 1e-4).sum() == zero)
for (p, r) in ((1, 0), (1, 1), (2, 1)):
    v = [V8(X) / size(X) for X in (act(expm(np.tensordot(rng.normal(size=70) * .15, boosts, 1)), tensor(*ranks(p, r))) for _ in range(20))]
    result("(%d,%d): V > 0 at 20 points" % (p, r), min(v) > 0, "smallest 8 V/|Theta|^2: %.3f" % min(v))

# ---------------------------------------------------------------- 7. indefinite matrices
print("7. Known points for indefinite matrices: the theorem would be false, or does not apply")
X = tensor([1, 1, 1, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 1, -1, -1]); result("SO(4) x SO(2,2): critical point with V = 0 (known)", abs(V8(X)) < 1e-12 and flat(X) < 1e-12)
X = tensor([1, 1, 1, 1, -1, -1, -1, -1], np.zeros(8)); result("SO(4,4): critical point with V > 0 (known)", V8(X) > 1 and flat(X) < 1e-12)
X = tensor([1] * 6 + [0, 0], [0] * 6 + [math.sqrt(2), -math.sqrt(2)]); result("SO(6) x SO(1,1): critical point with V < 0 (known)", V8(X) < -1 and flat(X) < 1e-12)

print("%d failed, %.0f s" % (len(failed), time.time() - START))
sys.exit(1 if failed else 0)
