"""Exact cross-round polyphase and rank-projected RS encoding checks."""
import json
import random

P = 2**31 - 2**24 + 1
G = 0x6AC49F88
E = 5


def root(n):
    assert n > 0 and n & (n - 1) == 0 and n <= 2**24
    return pow(G, 2**24 // n, P)


def add(a, b):
    return tuple((x + y) % P for x, y in zip(a, b))


def scale(a, b):
    return tuple(x * b % P for x in a)


def mul(a, b):
    t = [0] * 9
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            t[i + j] += x * y
    for i in range(8, 4, -1):
        t[i - 5] += t[i]
        t[i - 3] -= t[i]
    return tuple(x % P for x in t[:5])


ZERO = (0,) * E
ONE = (1, 0, 0, 0, 0)
THETA = (0, 1, 0, 0, 0)


def weights(challenges):
    w = [ONE]
    for a in challenges:
        b = add(ONE, scale(a, -1))
        w = [mul(x, y) for y in (b, a) for x in w]
    return w


def horner(a, x):
    t = ZERO
    for v in reversed(a):
        t = add(scale(t, x), v)
    return t


def encode(a, c, rate):
    n = len(a) // c
    h = n * rate
    g = root(h)
    return [[horner(a[v::c], pow(g, j, P)) for v in range(c)] for j in range(h)]


def projection(vectors):
    """Find original independent coordinate columns and linear reconstruction."""
    a = [list(v) for v in vectors]
    pivots = []
    for j in range(E):
        i = next((i for i in range(len(pivots), len(a)) if a[i][j]), None)
        if i is None:
            continue
        k = len(pivots)
        a[k], a[i] = a[i], a[k]
        a[k] = [x * pow(a[k][j], -1, P) % P for x in a[k]]
        for i in range(len(a)):
            if i != k:
                a[i] = [(x - a[i][j] * y) % P for x, y in zip(a[i], a[k])]
        pivots.append(j)
    basis = a[:len(pivots)]
    return pivots, basis


def restore(v, pivots, basis):
    return tuple(sum(x * b[j] for x, b in zip(v, basis)) % P for j in range(E))


def test():
    rng = random.Random(1901)
    count = 0
    for old_b in (2, 4, 8):
        for new_c in (2, 4, 8):
            for n in (new_c, new_c * 2, new_c * 4):
                for old_r in (1, 2, 4):
                    for stripes in (1, 2, 3, 0):
                        # stripes=0: ordinary extension-input transition.
                        random_e = lambda: tuple(rng.randrange(P) for _ in range(E))
                        ch = [random_e() for _ in range(old_b.bit_length() - 1)]
                        w = weights(ch)
                        if stripes:
                            lam = random_e()
                            power = ONE
                            coeff = []
                            for _ in range(stripes):
                                coeff.extend(mul(power, x) for x in w)
                                power = mul(power, lam)
                            a = [[rng.randrange(P) for _ in range(n * old_b)] for _ in range(stripes)]
                            f = [tuple(sum(coeff[s*old_b+v][j]*a[s][i*old_b+v]
                                           for s in range(stripes) for v in range(old_b)) % P
                                       for j in range(E)) for i in range(n)]
                            def old_fold(y):
                                return tuple(sum(coeff[s*old_b+v][j] *
                                                 horner([(x,0,0,0,0) for x in a[s][v::old_b]], y)[0]
                                                 for s in range(stripes) for v in range(old_b)) % P
                                             for j in range(E))
                            piv, basis = projection(coeff)
                            for x in f:
                                assert restore([x[j] for j in piv], piv, basis) == x
                        else:
                            a = [random_e() for _ in range(n * old_b)]
                            f = [tuple(sum(mul(w[v], a[i*old_b+v])[j] for v in range(old_b)) % P
                                       for j in range(E)) for i in range(n)]
                            def old_fold(y):
                                return tuple(sum(mul(w[v], horner(a[v::old_b], y))[j]
                                                 for v in range(old_b)) % P for j in range(E))
                            piv, basis = projection(f)
                        h = n * old_r
                        step = root(h)
                        omega = root(new_c)
                        inv = pow(new_c, -1, P)
                        # new rate = 8 * old rate; old rows recover every eighth row.
                        new = encode(f, new_c, 8 * old_r)
                        for zidx in range(h // new_c):
                            y = pow(step, zidx, P)
                            vals = [old_fold(y * pow(omega, j, P) % P) for j in range(new_c)]
                            for v in range(new_c):
                                got = tuple(sum(vals[j][k] * pow(omega, -j*v, P)
                                                for j in range(new_c)) * inv * pow(y, -v, P) % P
                                            for k in range(E))
                                assert got == new[8*zidx][v]
                        # Encode only original pivot coordinates, not a changed public basis.
                        proj_f = [tuple(x[j] if j in piv else 0 for j in range(E)) for x in f]
                        projected = encode(proj_f, new_c, 8 * old_r)
                        for row, ref in zip(projected, new):
                            for x, y in zip(row, ref):
                                assert restore([x[j] for j in piv], piv, basis) == y
                        count += 1
    t2 = mul(THETA, THETA)
    t4 = mul(t2, t2)
    w4 = weights([THETA, t2])
    assert len(projection(w4)[0]) == 4
    assert len(projection(w4 + [mul(THETA, w) for w in w4])[0]) == 5
    assert len(projection(weights([THETA, t2, t4]))[0]) == 5
    assert len(projection([ONE, ZERO])[0]) == 1
    assert len(projection([ZERO])[0]) == 0
    return count


def costs():
    # Strong control: split a padded NTT into cosets of the nonzero degree.
    # Each d-point transform: d*k add/sub, d*k/2-d+1 nontrivial twiddles.
    # Nonidentity cosets: d-1 input twists. Count each base op once.
    rows = []
    for name, folds, rate in [('core', [3,6,6], 1), ('compress',[2,4,4,4],5)]:
        m = 21
        for i, b in enumerate(folds[:-1]):
            m -= b
            B, C, R = 2**b, 2**folds[i+1], 2**(rate+3*i)
            n, d = 2**m, 2**m // C
            k = d.bit_length()-1
            old_h = n*R
            # one eighth of full codeword: old_h extension outputs.
            overlap = E*C*(R*(d*k+d*k//2) - (d-1))
            full = E*C*(8*R*(d*k+d*k//2) - (d-1))
            # recovery: inverse C-point FFT, and precombined 1/C*y^-v scale.
            # all C outputs scaled; at most one unity per group, ignore only
            # v=0 if C=1 (not in profiles). Count conservative candidate cost.
            recover = E*(old_h//C)*(C*folds[i+1] + C*folds[i+1]//2 - C+1 + C)
            # later rounds: optimistic cost with FREE extension multiplications
            # but ordinary dot accumulation and stated inverse FFT recovery.
            later_free = E*(B-1)*old_h + recover if i else None
            later_add_only = E*old_h*(B-1+folds[i+1]) if i else None
            first = []
            if i == 0:
                for K in (1,2,3,4,544):
                    cost = E*(2*B*K-1)*old_h + recover
                    first.append(dict(stripes=K, cost=cost, saving=overlap-cost))
            rank = []
            for r in range(1,6):
                # Reconstruction on all full-domain outputs, with r products
                # and r-1 additions for each omitted coordinate. No rank setup.
                cost = full*r//E + (E-r)*(2*r-1)*n*8*R
                rank.append(dict(rank=r,cost=cost,saving=full-cost))
            rows.append(dict(profile=name,transition=i,fold_width=B,next_width=C,degree=d,
                             old_rate=R,new_rate=8*R,old_rows=old_h,overlap_ops=overlap,
                             full_ops=full,recover_ops=recover,later_free_mult_ops=later_free,
                             later_add_only_ops=later_add_only,
                             first_stripe_cases=first,rank_cases=rank))
    return rows


def coset_rank_screen(profiles):
    # For h consecutive known shifts, predicting the next coset by a fixed
    # scalar mixture leaves F * diag(g^(a*t) * q(g^t)), q monic of degree h.
    # The coefficient nodes g^t are distinct. Rank >= max(d-h,0), attained
    # by making q vanish at min(d,h) chosen nodes. This is not a general
    # bound on frequency-dependent or nonlocal predictors.
    cases = 0
    for d in (8, 16, 32, 64):
        g = root(8*d)
        for h in range(1, 8):
            q = [1]
            for t in range(h):
                x = pow(g, (3*t) % d, P)
                v = [0]*(len(q)+1)
                for j, a in enumerate(q):
                    v[j] = (v[j]-a*x) % P
                    v[j+1] = (v[j+1]+a) % P
                q = v
            assert q[-1] == 1
            residual = [sum(a*pow(pow(g,t,P),j,P) for j,a in enumerate(q)) % P
                        for t in range(d)]
            assert sum(x != 0 for x in residual) == d-h
            cases += 1
    return dict(exact_cases=cases, profiles=[
        dict(profile=p['profile'], transition=p['transition'], degree=p['degree'],
             max_prior_cosets=p['new_rate']-1,
             residual_rank_min=max(0,p['degree']-p['new_rate']+1))
        for p in profiles])


if __name__ == '__main__':
    ps = costs()
    print(json.dumps(dict(exact_cases=test(), profiles=ps,
                          coset_rank=coset_rank_screen(ps)), indent=2))
