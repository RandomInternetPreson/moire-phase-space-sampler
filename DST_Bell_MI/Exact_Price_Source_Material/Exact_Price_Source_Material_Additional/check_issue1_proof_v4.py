#!/usr/bin/env python3
"""
check_issue1_proof_v4.py

Independent check of the proof sketch posted as GitHub issue #1 on
moire-phase-space-sampler ("Analytic proof of the CHSH price surface
(Conjecture 1)"), against the constraint set of the repo's own
price_surface_lp.py.

Three parts:
  A. Lower bound, exact:  enumerate the 81 strategies and check the two
     claimed facts about t_i (sum <= 0, range [-3/2, 1/2]).  With those,
     eta^2 (S+2) - 4 eta <= 6 M follows by a two-line argument (printed).
  B. Upper bound, exact:  build the issue's construction in Fractions at a
     grid of rational (S, eta), check EVERY constraint of price_surface_lp.py
     exactly, and compare the achieved M with Eq. (1).
  C. Cross-check, float:  solve the LP itself (HiGHS) at points outside the
     paper's tested window (eta down to 0.3, S up to 4) and compare.

No code is shared with the repo's scripts; the constraint list was re-typed
from price_surface_lp.py.

v2 (2026-12-22) adds the pinned-correlator form, used by certify_frontier.py
and by Theorem 1 of the paper: part B also requires each of the four
coincidence correlators to equal sigma_i * S / 4, and part C solves the LP
both with only the CHSH combination fixed and with the four correlators
pinned.  Part A also confirms that the strategies with sum_i t_i = 0 are
exactly the classes C_1..C_4, D and N of the paper's proof.

v3 (2026-12-22) adds part D, for unequal efficiencies eta_A, eta_B (singles
rates eta_A and eta_B, coincidence rate eta_A*eta_B; paper v9, Sec. 11):
  D1. exact: wherever  eta_A*eta_B*(S+2) - 2*(eta_A+eta_B) > 0,  the first
      construction of the proof, with masses adjusted to the two
      efficiencies, satisfies every constraint and has
      6 M = eta_A*eta_B*(S+2) - 2*(eta_A+eta_B);
  D2. float: the linear program with unequal efficiencies equals
      max{0, that expression / 6}, zero region included.
Parts A, B and C are unchanged from v2.

v4 (2026-12-22) adds part E, for correlators pinned individually at
sigma_i E_i = e_i with sum_i e_i = S (symmetric efficiency eta):
  E1. exact: wherever Eq. (1) is positive, the distributions
        q_i = eta^2 (1 - e_i)/2 on C_i,  eta^2 (1 - e_k)/2 + M on C_k (k != i),
        D and N as in the first construction,
      satisfy every constraint, reproduce each pinned correlator, and have
      all six distances equal to M = Eq. (1);
  E2. float: the linear program with the four correlators pinned equals
      max{0, Eq. (1) at the largest CHSH combination}, including points
      where another sign pattern gives the largest combination and points
      in the zero region.
Part D is unchanged from v3.
"""
import itertools, random, sys
from fractions import Fraction as Fr

VALS = (1, -1, 0)
STRATS = [(a1, a2, b1, b2) for a1 in VALS for a2 in VALS
          for b1 in VALS for b2 in VALS]            # 81
PAIRS = [(0, 0), (0, 1), (1, 0), (1, 1)]            # (Alice idx, Bob idx)
SIGN = [+1, -1, +1, +1]                             # repo's chsh_sign


def AB(s, k):
    ia, ib = PAIRS[k]
    return s[ia], s[2 + ib]


# ---------------------------------------------------------------- part A
def t(s, k):
    a, b = AB(s, k)
    return Fr(SIGN[k] * a * b) + Fr(abs(a * b) - abs(a) - abs(b), 2)


def part_A():
    worst_sum = max(sum(t(s, k) for k in range(4)) for s in STRATS)
    lo = min(t(s, k) for s in STRATS for k in range(4))
    hi = max(t(s, k) for s in STRATS for k in range(4))
    print("A. lower bound")
    print(f"   max over 81 strategies of sum_i t_i = {worst_sum}   (claim: <= 0)")
    print(f"   range of t_i = [{lo}, {hi}]            (claim: [-3/2, 1/2])")
    ok = worst_sum <= 0 and lo == Fr(-3, 2) and hi == Fr(1, 2)
    tight = {s for s in STRATS if sum(t(s, k) for k in range(4)) == 0}
    print(f"   strategies with sum_i t_i = 0 (tight): {len(tight)}")
    classes_union = set(sum(LOSE.values(), [])) | set(ONE_OFF) | {NOCLICK}
    same = tight == classes_union
    print(f"   tight set equals C_1..C_4 u D u N (8 + 8 + 1): {same}")
    return ok and same


# ---------------------------------------------------------------- part B
def conj(S, eta):
    return max(Fr(0), eta * ((S + 2) * eta - 4) / 6)


def classes():
    """Strategy classes used by the construction."""
    allclick = [s for s in STRATS if 0 not in s]
    lose = {k: [] for k in range(4)}        # all-click, CHSH = +2, lose pair k
    for s in allclick:
        w = [SIGN[k] * AB(s, k)[0] * AB(s, k)[1] for k in range(4)]
        if sum(w) == 2:
            lose[w.index(-1)].append(s)
    assert all(len(v) == 2 for v in lose.values())
    # exactly one local setting disabled, wins on both surviving pairs
    one_off = []
    for s in STRATS:
        if sum(1 for x in s if x == 0) != 1:
            continue
        surv = [k for k in range(4) if AB(s, k)[0] != 0 and AB(s, k)[1] != 0]
        if all(SIGN[k] * AB(s, k)[0] * AB(s, k)[1] == 1 for k in surv):
            one_off.append(s)
    assert len(one_off) == 8
    alice_only = [s for s in STRATS if s[0] != 0 and s[1] != 0 and s[2] == 0 and s[3] == 0]
    bob_only = [s for s in STRATS if s[0] == 0 and s[1] == 0 and s[2] != 0 and s[3] != 0]
    assert len(alice_only) == 4 and len(bob_only) == 4
    return lose, one_off, alice_only, bob_only


LOSE, ONE_OFF, A_ONLY, B_ONLY = classes()
NOCLICK = (0, 0, 0, 0)


def add(q, strategies, mass):
    for s in strategies:
        q[s] = q.get(s, Fr(0)) + mass / len(strategies)


def flip_alice(q):
    return {(-s[0], -s[1], s[2], s[3]): m for s, m in q.items()}


def mix(q, lam):
    """(1-lam) q + lam * (q with Alice's outcomes reversed)."""
    out = {}
    for s, m in q.items():
        out[s] = out.get(s, Fr(0)) + (1 - lam) * m
    for s, m in flip_alice(q).items():
        out[s] = out.get(s, Fr(0)) + lam * m
    return out


def construction(S, eta):
    """Four distributions q_k per the issue's recipe.  Returns list of dicts."""
    thr = Fr(2, 3)
    if eta >= thr:
        F = eta * (3 * eta - 2)
        delta = (eta * eta * (S + 2) - 4 * eta) / 8
        if delta > 0:
            qs = []
            for k in range(4):
                q = {}
                for j in range(4):
                    add(q, LOSE[j], F / 4 - delta if j == k else F / 4 + delta / 3)
                add(q, ONE_OFF, 4 * eta * (1 - eta))
                add(q, [NOCLICK], (1 - eta) ** 2)
                qs.append(q)
            return qs
        q = {}
        for j in range(4):
            add(q, LOSE[j], F / 4)
        add(q, ONE_OFF, 4 * eta * (1 - eta))
        add(q, [NOCLICK], (1 - eta) ** 2)
        Smax = 4 / eta - 2
    else:
        q = {}
        add(q, ONE_OFF, 2 * eta * eta)
        add(q, A_ONLY, (2 * eta - 3 * eta * eta) / 2)
        add(q, B_ONLY, (2 * eta - 3 * eta * eta) / 2)
        add(q, [NOCLICK], (1 - eta) ** 2)
        Smax = Fr(4)
    lam = (1 - S / Smax) / 2            # S = (1 - 2 lam) Smax
    assert 0 <= lam <= 1
    q = mix(q, lam)
    return [q, q, q, q]


def check(S, eta):
    """Exact check of every price_surface_lp.py constraint.  Returns (ok, M)."""
    qs = construction(S, eta)
    chsh = Fr(0)
    for k, q in enumerate(qs):
        if any(m < 0 for m in q.values()):
            return False, None, "negative weight"
        ex = lambda f: sum(m * f(*AB(s, k)) for s, m in q.items())
        if sum(q.values()) != 1:
            return False, None, "normalisation"
        if ex(lambda a, b: abs(a * b)) != eta * eta:
            return False, None, "coincidence rate"
        if ex(lambda a, b: abs(a)) != eta or ex(lambda a, b: abs(b)) != eta:
            return False, None, "singles rate"
        for f in (lambda a, b: a * abs(b), lambda a, b: abs(a) * b,
                  lambda a, b: a, lambda a, b: b):
            if ex(f) != 0:
                return False, None, "marginal"
        corr = SIGN[k] * ex(lambda a, b: a * b)
        if corr != S * eta * eta / 4:
            return False, None, "correlator at one pair differs from S/4"
        chsh += corr
    if chsh != S * eta * eta:
        return False, None, "CHSH value"
    M = Fr(0)
    for i, j in itertools.combinations(range(4), 2):
        keys = set(qs[i]) | set(qs[j])
        tv = sum(abs(qs[i].get(s, Fr(0)) - qs[j].get(s, Fr(0))) for s in keys) / 2
        M = max(M, tv)
    return True, M, ""


def part_B():
    print("B. upper bound (construction), exact rational arithmetic, each correlator = sigma_i S/4")
    etas = [Fr(n, 40) for n in range(1, 41)]             # 1/40 .. 1
    Ss = [Fr(n, 20) for n in range(0, 81)]               # 0 .. 4
    pts = [(S, e) for S in Ss for e in etas]
    rnd = random.Random(20261215)
    pts += [(Fr(rnd.randint(0, 4000), 1000), Fr(rnd.randint(1, 1000), 1000))
            for _ in range(2000)]
    # the paper's own certified rational points
    ladder = [(Fr(21, 10), Fr(1)), (Fr(5, 2), Fr(1)), (Fr(5, 2), Fr(19, 20)),
              (Fr(27, 10), Fr(9, 10)), (Fr(29, 10), Fr(19, 20)), (Fr(17, 5), Fr(17, 20))]
    pts += ladder
    bad = 0
    npos = 0
    for S, e in pts:
        ok, M, why = check(S, e)
        if not ok or M != conj(S, e):
            bad += 1
            if bad <= 10:
                print(f"   FAIL S={S} eta={e}: {why or f'M={M} vs {conj(S, e)}'}")
        elif M > 0:
            npos += 1
    print(f"   points checked: {len(pts)}   failures: {bad}   (points with M > 0: {npos})")
    for S, e in ladder:
        print(f"   ladder M({S}, {e}) = {check(S, e)[1]}")
    return bad == 0


# ---------------------------------------------------------------- part C
def part_C():
    try:
        import numpy as np
        from scipy.optimize import linprog
    except Exception as ex:                                  # pragma: no cover
        print("C. skipped (numpy/scipy missing):", ex)
        return True
    NS = 81
    cmb = list(itertools.combinations(range(4), 2))

    def lp(S, eta, pinned=False):
        nq = 4 * NS
        nvar = nq + len(cmb) * NS + 1
        c = np.zeros(nvar); c[-1] = 1
        Aeq, beq = [], []
        chsh = np.zeros(nvar)
        for k in range(4):
            A = np.array([AB(s, k)[0] for s in STRATS], float)
            B = np.array([AB(s, k)[1] for s in STRATS], float)
            aA, aB = abs(A), abs(B)
            for vec, rhs in ((np.ones(NS), 1), (aA * aB, eta * eta), (aA, eta), (aB, eta),
                             (A * aB, 0), (aA * B, 0), (A, 0), (B, 0)):
                r = np.zeros(nvar); r[k * NS:(k + 1) * NS] = vec
                Aeq.append(r); beq.append(rhs)
            chsh[k * NS:(k + 1) * NS] = SIGN[k] * A * B
            if pinned:                      # each correlator fixed at sigma_k S/4
                r = np.zeros(nvar); r[k * NS:(k + 1) * NS] = SIGN[k] * A * B
                Aeq.append(r); beq.append(S * eta * eta / 4)
        if not pinned:                      # only the CHSH combination fixed
            Aeq.append(chsh); beq.append(S * eta * eta)
        Aub, bub = [], []
        for p, (i, j) in enumerate(cmb):
            for s in range(NS):
                for sg in (1, -1):
                    r = np.zeros(nvar)
                    r[i * NS + s] = sg; r[j * NS + s] = -sg; r[nq + p * NS + s] = -1
                    Aub.append(r); bub.append(0)
            r = np.zeros(nvar); r[nq + p * NS:nq + (p + 1) * NS] = 1; r[-1] = -1
            Aub.append(r); bub.append(0)
        res = linprog(c, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq),
                      b_eq=np.array(beq), bounds=[(0, None)] * nvar, method="highs")
        return res.x[-1] / 2 if res.status == 0 else float("nan")

    print("C. LP cross-check outside the paper's window (float, HiGHS)")
    worst = 0.0
    pts = [(S, e) for e in (0.30, 0.50, 0.60, 2 / 3, 0.70, 0.75, 0.80, 0.90, 1.00)
           for S in (0.0, 1.0, 2.0, 2.5, 2 * 2 ** 0.5, 3.4, 3.8, 4.0)]
    for S, e in pts:
        m = lp(S, e)
        mp = lp(S, e, pinned=True)
        cj = max(0.0, e * ((S + 2) * e - 4) / 6)
        worst = max(worst, abs(m - cj), abs(mp - cj))
        flag = "" if max(abs(m - cj), abs(mp - cj)) < 1e-9 else "   <-- MISMATCH"
        print(f"   S={S:6.4f} eta={e:6.4f}  LP={m:.12f}  LP(pinned)={mp:.12f}  Eq.(1)={cj:.12f}{flag}")
    print(f"   max |LP - Eq.(1)| over {len(pts)} points, both forms: {worst:.2e}")
    return worst < 1e-9


# ---------------------------------------------------------------- part D
def bound_uneq(S, eA, eB):
    return (eA * eB * (S + 2) - 2 * (eA + eB)) / 6


D_ALICE = [s for s in ONE_OFF if s[0] == 0 or s[1] == 0]   # dark setting on Alice's side
D_BOB = [s for s in ONE_OFF if s[2] == 0 or s[3] == 0]     # dark setting on Bob's side
assert len(D_ALICE) == 4 and len(D_BOB) == 4


def check_uneq(S, eA, eB):
    """Exact check of the unequal-efficiency construction (bound > 0 only)."""
    F = 3 * eA * eB - eA - eB
    delta = (eA * eB * (S + 2) - 2 * (eA + eB)) / 8
    qs = []
    for k in range(4):
        q = {}
        for j in range(4):
            add(q, LOSE[j], F / 4 - delta if j == k else F / 4 + delta / 3)
        add(q, D_ALICE, 2 * eB * (1 - eA))
        add(q, D_BOB, 2 * eA * (1 - eB))
        add(q, [NOCLICK], (1 - eA) * (1 - eB))
        qs.append(q)
    chsh = Fr(0)
    for k, q in enumerate(qs):
        if any(m < 0 for m in q.values()):
            return False, None, "negative weight"
        ex = lambda f: sum(m * f(*AB(s, k)) for s, m in q.items())
        if sum(q.values()) != 1:
            return False, None, "normalisation"
        if ex(lambda a, b: abs(a * b)) != eA * eB:
            return False, None, "coincidence rate"
        if ex(lambda a, b: abs(a)) != eA or ex(lambda a, b: abs(b)) != eB:
            return False, None, "singles rate"
        for f in (lambda a, b: a * abs(b), lambda a, b: abs(a) * b,
                  lambda a, b: a, lambda a, b: b):
            if ex(f) != 0:
                return False, None, "marginal"
        corr = SIGN[k] * ex(lambda a, b: a * b)
        if corr != S * eA * eB / 4:
            return False, None, "correlator at one pair differs from S/4"
        chsh += corr
    if chsh != S * eA * eB:
        return False, None, "CHSH value"
    M = Fr(0)
    for i, j in itertools.combinations(range(4), 2):
        keys = set(qs[i]) | set(qs[j])
        M = max(M, sum(abs(qs[i].get(s, Fr(0)) - qs[j].get(s, Fr(0))) for s in keys) / 2)
    return True, M, ""


def part_D():
    print("D. unequal efficiencies eta_A, eta_B")
    # D1: exact, positive region
    etas = [Fr(n, 20) for n in range(1, 21)]
    Ss = [Fr(n, 10) for n in range(0, 41)]
    pts = [(S, a, b) for S in Ss for a in etas for b in etas
           if a != b and bound_uneq(S, a, b) > 0]
    bad = 0
    for S, a, b in pts:
        ok, M, why = check_uneq(S, a, b)
        if not ok or M != bound_uneq(S, a, b):
            bad += 1
            if bad <= 10:
                print(f"   FAIL S={S} eta_A={a} eta_B={b}: {why or f'M={M} vs {bound_uneq(S, a, b)}'}")
    print(f"   D1 exact construction, bound > 0, eta_A != eta_B: {len(pts)} points, failures: {bad}")
    ok1 = bad == 0 and len(pts) > 0
    # D2: LP, zero region included
    try:
        import numpy as np
        from scipy.optimize import linprog
    except Exception as ex:                                  # pragma: no cover
        print("   D2 skipped (numpy/scipy missing):", ex)
        return ok1
    NS = 81
    cmb = list(itertools.combinations(range(4), 2))

    def lp(S, eA, eB):
        nq = 4 * NS
        nvar = nq + len(cmb) * NS + 1
        c = np.zeros(nvar); c[-1] = 1
        Aeq, beq = [], []
        chsh = np.zeros(nvar)
        for k in range(4):
            A = np.array([AB(s, k)[0] for s in STRATS], float)
            B = np.array([AB(s, k)[1] for s in STRATS], float)
            aA, aB = abs(A), abs(B)
            for vec, rhs in ((np.ones(NS), 1), (aA * aB, eA * eB), (aA, eA), (aB, eB),
                             (A * aB, 0), (aA * B, 0), (A, 0), (B, 0)):
                r = np.zeros(nvar); r[k * NS:(k + 1) * NS] = vec
                Aeq.append(r); beq.append(rhs)
            chsh[k * NS:(k + 1) * NS] = SIGN[k] * A * B
        Aeq.append(chsh); beq.append(S * eA * eB)
        Aub, bub = [], []
        for p, (i, j) in enumerate(cmb):
            for s in range(NS):
                for sg in (1, -1):
                    r = np.zeros(nvar)
                    r[i * NS + s] = sg; r[j * NS + s] = -sg; r[nq + p * NS + s] = -1
                    Aub.append(r); bub.append(0)
            r = np.zeros(nvar); r[nq + p * NS:nq + (p + 1) * NS] = 1; r[-1] = -1
            Aub.append(r); bub.append(0)
        res = linprog(c, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq),
                      b_eq=np.array(beq), bounds=[(0, None)] * nvar, method="highs")
        return res.x[-1] / 2 if res.status == 0 else float("nan")

    ev = (0.30, 0.50, 0.70, 0.80, 0.90, 1.00)
    lp_pts = [(S, a, b) for a in ev for b in ev if a < b
              for S in (0.0, 2.0, 2 * 2 ** 0.5, 3.4, 4.0)]
    worst = 0.0; npos = 0
    for S, a, b in lp_pts:
        m = lp(S, a, b)
        cj = max(0.0, (a * b * (S + 2) - 2 * (a + b)) / 6)
        npos += cj > 0
        d = abs(m - cj); worst = max(worst, d)
        flag = "" if d < 1e-9 else "   <-- MISMATCH"
        print(f"   S={S:6.4f} eta_A={a:4.2f} eta_B={b:4.2f}  LP={m:.12f}  bound={cj:.12f}{flag}")
    print(f"   D2 max |LP - max(0, bound)| over {len(lp_pts)} points ({npos} with bound > 0): {worst:.2e}")
    return ok1 and worst < 1e-9


# ---------------------------------------------------------------- part E
def check_pinned(e, eta):
    """Exact check of the pinned-correlator construction (Eq. (1) > 0 only).
    e = (e_1..e_4), e_k = sigma_k E_k."""
    S = sum(e)
    M = conj(S, eta)
    qs = []
    for i in range(4):
        q = {}
        for k in range(4):
            add(q, LOSE[k], eta * eta * (1 - e[k]) / 2 + (0 if k == i else M))
        add(q, ONE_OFF, 4 * eta * (1 - eta))
        add(q, [NOCLICK], (1 - eta) ** 2)
        qs.append(q)
    for k, q in enumerate(qs):
        if any(m < 0 for m in q.values()):
            return False, None, "negative weight"
        ex = lambda f: sum(m * f(*AB(s, k)) for s, m in q.items())
        if sum(q.values()) != 1:
            return False, None, "normalisation"
        if ex(lambda a, b: abs(a * b)) != eta * eta:
            return False, None, "coincidence rate"
        if ex(lambda a, b: abs(a)) != eta or ex(lambda a, b: abs(b)) != eta:
            return False, None, "singles rate"
        for f in (lambda a, b: a * abs(b), lambda a, b: abs(a) * b,
                  lambda a, b: a, lambda a, b: b):
            if ex(f) != 0:
                return False, None, "marginal"
        if SIGN[k] * ex(lambda a, b: a * b) != eta * eta * e[k]:
            return False, None, "pinned correlator not reproduced"
    dists = []
    for i, j in itertools.combinations(range(4), 2):
        keys = set(qs[i]) | set(qs[j])
        dists.append(sum(abs(qs[i].get(s, Fr(0)) - qs[j].get(s, Fr(0))) for s in keys) / 2)
    if len(set(dists)) != 1:
        return False, None, "the six distances are not equal"
    return True, dists[0], ""


EVEN_FLIPS = [f for f in itertools.product((1, -1), repeat=4) if f.count(-1) % 2 == 0]


def s_max(e):
    """Largest CHSH combination of the pinned correlators, over all sign patterns."""
    return max(sum(f[k] * e[k] for k in range(4)) for f in EVEN_FLIPS)


def part_E():
    print("E. correlators pinned individually (symmetric efficiency)")
    rnd = random.Random(2026122204)
    pts = []
    while len(pts) < 600:
        eta = Fr(rnd.randint(14, 20), 20)
        e = tuple(Fr(rnd.randint(-4, 20), 20) for _ in range(4))
        if len(set(e)) > 1 and conj(sum(e), eta) > 0:
            pts.append((e, eta))
    bad = 0
    for e, eta in pts:
        ok, M, why = check_pinned(e, eta)
        if not ok or M != conj(sum(e), eta):
            bad += 1
            if bad <= 10:
                print(f"   FAIL e={e} eta={eta}: {why or f'M={M} vs {conj(sum(e), eta)}'}")
    print(f"   E1 exact construction, Eq. (1) > 0, unequal pinned correlators: {len(pts)} points, failures: {bad}")
    ok1 = bad == 0
    try:
        import numpy as np
        from scipy.optimize import linprog
    except Exception as ex:                                  # pragma: no cover
        print("   E2 skipped (numpy/scipy missing):", ex)
        return ok1
    NS = 81
    cmb = list(itertools.combinations(range(4), 2))

    def lp(e, eta):
        nq = 4 * NS
        nvar = nq + len(cmb) * NS + 1
        c = np.zeros(nvar); c[-1] = 1
        Aeq, beq = [], []
        for k in range(4):
            A = np.array([AB(s, k)[0] for s in STRATS], float)
            B = np.array([AB(s, k)[1] for s in STRATS], float)
            aA, aB = abs(A), abs(B)
            for vec, rhs in ((np.ones(NS), 1), (aA * aB, eta * eta), (aA, eta), (aB, eta),
                             (A * aB, 0), (aA * B, 0), (A, 0), (B, 0),
                             (SIGN[k] * A * B, eta * eta * e[k])):
                r = np.zeros(nvar); r[k * NS:(k + 1) * NS] = vec
                Aeq.append(r); beq.append(rhs)
        Aub, bub = [], []
        for p, (i, j) in enumerate(cmb):
            for s in range(NS):
                for sg in (1, -1):
                    r = np.zeros(nvar)
                    r[i * NS + s] = sg; r[j * NS + s] = -sg; r[nq + p * NS + s] = -1
                    Aub.append(r); bub.append(0)
            r = np.zeros(nvar); r[nq + p * NS:nq + (p + 1) * NS] = 1; r[-1] = -1
            Aub.append(r); bub.append(0)
        res = linprog(c, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq),
                      b_eq=np.array(beq), bounds=[(0, None)] * nvar, method="highs")
        return res.x[-1] / 2 if res.status == 0 else float("nan")

    def predicted(e, eta):
        S = s_max(e)
        return max(0.0, eta * ((S + 2) * eta - 4) / 6)

    groups = {"positive": [], "other sign pattern largest": [], "zero region": []}
    for e, eta in pts[:40]:
        groups["positive"].append((tuple(float(x) for x in e), float(eta)))
    for (e, eta), f in zip(pts[40:55], itertools.cycle(EVEN_FLIPS[1:7])):
        groups["other sign pattern largest"].append(
            (tuple(float(f[k] * e[k]) for k in range(4)), float(eta)))
    while len(groups["zero region"]) < 60:
        eta = rnd.randint(10, 20) / 20
        e = tuple(rnd.randint(-20, 20) / 20 for _ in range(4))
        if predicted(e, eta) == 0.0:
            groups["zero region"].append((e, eta))
    ok2 = True
    for name, g in groups.items():
        worst = 0.0
        for e, eta in g:
            m = lp(e, eta)
            d = abs(m - predicted(e, eta))
            worst = max(worst, d) if d == d else float("inf")
            if not d < 1e-9:
                print(f"   MISMATCH [{name}] e={e} eta={eta}: LP={m:.12f} predicted={predicted(e, eta):.12f}")
        print(f"   E2 LP, {name}: {len(g)} points, max |LP - prediction| = {worst:.2e}")
        ok2 = ok2 and worst < 1e-9
    return ok1 and ok2


if __name__ == "__main__":
    a = part_A()
    b = part_B()
    c = part_C()
    d = part_D()
    e = part_E()
    print()
    print("A (lower bound facts)   :", "PASS" if a else "FAIL")
    print("B (construction)        :", "PASS" if b else "FAIL")
    print("C (LP cross-check)      :", "PASS" if c else "FAIL")
    print("D (unequal efficiencies):", "PASS" if d else "FAIL")
    print("E (pinned correlators)  :", "PASS" if e else "FAIL")
    sys.exit(0 if (a and b and c and d and e) else 1)
