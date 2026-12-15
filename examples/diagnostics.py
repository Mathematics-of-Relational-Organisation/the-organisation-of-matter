"""Independent finite checks of the certificates and the monitored shell."""
from cmath import exp
from collections import Counter
from itertools import combinations, permutations, product
from math import acos, acosh, atanh, comb, cos, cosh, exp as real_exp, factorial, log, pi, prod, sin, sqrt, tanh
from matter import check, close


def marginal_entropy(law, *sites):
    weights = Counter()
    for word, prob in law.items():
        weights[tuple(word[j] for j in sites)] += prob
    return -sum(w*log(w) for w in weights.values() if w)


def complementary_factors():
    # The pure single-excitation state has amplitudes sqrt(p) on A, R, T.
    # In each restriction the excitation inside the cut is one coherent
    # vector, orthogonal to the vacuum left by an excitation outside it.
    def binary(p):
        return -sum(w*log(w) for w in (p, 1-p) if w)

    for a, r, t in permutations((.125, .25, .625)):
        ar = binary(a) + binary(r) - binary(a+r)
        at = binary(a) + binary(t) - binary(a+t)
        close(ar+at, 2*binary(a))
    # In |+0>, S = D_2 tensor M_2 has a shared centre. The diagonal
    # bit A and its commutant reading are the same classical variable.
    law = {(0, 0, 0): .5, (1, 0, 1): .5}

    def entropy(*sites):
        return marginal_entropy(law, *sites)

    shared = sum(entropy(0)+entropy(j)-entropy(0, j) for j in (1, 2))
    close(shared, log(2))
    check(shared < 2*entropy(0))
    print("Theorem 1.2 · complementary matrix factors and a shared classical bit")


def skew_pair():
    # A complex rank-two pair in dimension three. Its kernel distinguishes
    # the purity inequality from an operator lower bound.
    A = ((0, .5, .5j), (-.5, 0, 0), (-.5j, 0, 0))
    def inner(x, y):
        return sum(a.conjugate()*b for a, b in zip(x, y))

    def J(v):
        return [inner(v, row) for row in A]

    rho = [[inner(y, x) for y in A] for x in A]
    close(sum(row[i] for i, row in enumerate(rho)), 1)
    purity = sum(abs(a)**2 for row in rho for a in row)
    close(purity, .5)
    check(purity >= 1/3)
    for v, lam in [((1, 0, 0), .5), ((0, 1, 1j), .5), ((0, 1, -1j), 0)]:
        w = J(v)
        close(inner(v, w), 0)
        close(inner(w, w), lam*inner(v, v))
        for row, component, x in zip(rho, J(w), v):
            close(sum(a*b for a, b in zip(row, v)), lam*x)
            close(component, -lam*x)
    print("Theorems 1.1 and 1.3 · rank-deficient marginal, purity and antilinear square")


def pair_tests():
    for k in range(2, 6):
        # On the symmetric sector, express H as a sum of column outer
        # products. Verify its lowest eigenvector in the uniform subspace.
        pairs = list(combinations(range(k), 2))
        gap = (k + 2 - sqrt((k + 2)**2 - 8)) / 4
        y = 1 / (sqrt(2) * (gap - .5))
        v = [1.] * k + [y] * len(pairs)
        hv = [1.] * k + [0.] * len(pairs)
        for m, (i, j) in enumerate(pairs, k):
            amp = (v[i] + v[j]) / 2 + v[m] / sqrt(2)
            hv[i] += amp / 2
            hv[j] += amp / 2
            hv[m] += amp / sqrt(2)
        for a, b in zip(v, hv):
            close(b, gap * a)

        # Fourth roots in the matched basis. Test the full second moment,
        # including the entries between unlike pairs of coordinates.
        roots = [(1,) + row for row in product((1, 1j, -1, -1j), repeat=k-1)]
        for i, j, r, s in product(range(k), repeat=4):
            avg = sum(z[i]*z[j]*(z[r]*z[s]).conjugate() for z in roots) / len(roots)
            observed = (avg + (i == j == r == s)) / (k*(k+1))
            expected = ((i == r and j == s) + (i == s and j == r)) / (k*(k+1))
            close(observed, expected)
        for n in range(2, k+1):
            # Uniform and nonuniform mixtures of Slater basis states.
            subsets = list(combinations(range(k), n))
            for weights in ([1]*len(subsets), range(1, len(subsets)+1)):
                p = [w/sum(weights) for w in weights]
                lam = [sum(w for a, w in zip(subsets, p) if i in a)/n for i in range(k)]
                entropy = lambda q: -sum(x*log(x) for x in q if x)
                e = sum(prod(lam[i] for i in a) for a in subsets)
                corr = n*entropy(lam) - entropy(p)
                floor = n*log(k) - log(comb(k, n))
                check(corr + 1e-12 >= -log(e) >= floor - 1e-12)
                if max(p) == min(p):
                    close(corr, floor)
                if n == 2:
                    close(e, (1-sum(x*x for x in lam))/2)
    print("Chapter 1 · incidence gap, fourth roots and correlation floor for k = 2 through 5")


def folds():
    for k in range(2, 6):
        def sign(word):
            return (-1)**sum(a > b for a, b in combinations(word, 2))

        basis = list(permutations(range(k)))
        amplitudes = {w: sign(w)/sqrt(factorial(k)) for w in basis}
        close(sum(a*a for a in amplitudes.values()), 1)
        # Pinch the event 'first slot equals zero' before reading the swap.
        for j in range(1, k):
            mean = 0.
            for w, a in amplitudes.items():
                u = list(w)
                u[0], u[j] = u[j], u[0]
                if (w[0] == 0) == (u[0] == 0):
                    mean += a * amplitudes[tuple(u)]
            close(mean, -1+2/k)
        # Export the first slot to the ready receiver. Project AB and sum
        # squared amplitudes over orthogonal R labels.
        conditional = [sum(a*amplitudes.get((0,)+w[1:], 0)
                           for w, a in amplitudes.items() if w[0] == r)
                       for r in range(k)]
        close(sum(u*u for u in conditional), 1/k**2)
        close(sum(a*a for w, a in amplitudes.items() if w[0] == 0), 1/k)
        if k == 3:
            # Trace out A. Decorrelation across A|BC keeps this BC marginal,
            # whereas independence of all three cells gives I_9/9 on BC.
            pairs = list(product(range(k), repeat=2))
            swaps = [0., 0.]
            for u, v in product(pairs, repeat=2):
                bc = sum(amplitudes.get((a,)+u, 0)*amplitudes.get((a,)+v, 0)
                         for a in range(k))
                close(bc, ((u == v) - (u == v[::-1]))/6)
                if u == v[::-1]:
                    swaps[0] += bc
                    swaps[1] += (u == v)/9
            close(swaps[0], -1)
            close(swaps[1], 1/3)
    pauli = {tuple(sorted(word)) for word in product("IXYZ", repeat=4)}
    check(len(pauli) == 35)
    # A single complete three-fold spans the full singlet sector.
    dimensions = [2*factorial(3*m)//(factorial(m)*factorial(m+1)*factorial(m+2))
                  for m in (1, 2, 3)]
    check(dimensions == [1, 5, 42])
    print("Chapter 2 · export, pinched swaps, 35 symmetrised classes and singlet dimensions")


def bridges():
    for d in range(2, 6):
        for n in range(1, d+1):
            counts = Counter()
            for word in product(range(d), repeat=n):
                mask, phase = 0, 1
                for i in reversed(word):
                    if mask & (1 << i):
                        phase = 0
                        break
                    phase *= (-1)**((mask & ((1 << i)-1)).bit_count())
                    mask |= 1 << i
                if len(set(word)) < n:
                    check(phase == 0)
                else:
                    check(phase == (-1)**sum(i > j for i, j in combinations(word, 2)))
                    counts[mask] += 1
            check(len(counts) == comb(d, n) and set(counts.values()) == {factorial(n)})
    for nu in (-3, -.5, 0, .7, 2):
        def cost(v):
            p = 1/(1+real_exp(-v))
            return log(2)+p*log(p)+(1-p)*log(1-p)
        h = 1e-5
        close((cost(nu+h)-cost(nu-h))/(2*h), nu/(4*cosh(nu/2)**2), 1e-9)
    # Project the two Bell states onto the product X eigenvectors.
    for sign in (-1, 1):
        law = Counter()
        for a, b in product((-1, 1), repeat=2):
            law[a+b] += abs((b+sign*a)/(2*sqrt(2)))**2
        close(sum(k*p for k, p in law.items()), 0)
        expected = (0, 1, 0) if sign == -1 else (.5, 0, .5)
        for k, prob in zip((-2, 0, 2), expected):
            close(law[k], prob)
    print("Chapter 3 · Jordan–Wigner signs, line derivative and additive measurement laws")


def charge_channels():
    # Measure Q = diag(0,1,2) and prepare one vector per outcome.
    zero, two = (1, 0, 0), (0, 0, 1)
    coherent = (1/sqrt(2), 0, 1/sqrt(2))
    reset = (zero, zero, zero)
    keep_mean = (zero, coherent, two)

    def channel(outputs, rho):
        return [[sum(rho[k][k]*v[i]*v[j].conjugate() for k, v in enumerate(outputs))
                 for j in range(3)] for i in range(3)]

    def mean(rho):
        return rho[1][1] + 2*rho[2][2]

    def rotate(rho, t):
        return [[exp(1j*t*(i-j))*rho[i][j] for j in range(3)] for i in range(3)]

    # Check the two linear identities on a matrix-unit basis.
    for a, b in product(range(3), repeat=2):
        unit = [[int(i == a and j == b) for j in range(3)] for i in range(3)]
        close(mean(channel(keep_mean, unit)), mean(unit))
        for t in (.37, pi/2):
            left = channel(reset, rotate(unit, t))
            right = rotate(channel(reset, unit), t)
            for i, j in product(range(3), repeat=2):
                close(left[i][j], right[i][j])
        if a == b == 1:
            close(mean(unit), 1)
            close(mean(channel(reset, unit)), 0)
            close(channel(keep_mean, rotate(unit, pi/2))[0][2], .5)
            close(rotate(channel(keep_mean, unit), pi/2)[0][2], -.5)
    print("Section 3.4 · covariance and mean preservation in two three-level channels")


def occupation_and_phase():
    def entropy(weights):
        return -sum(p*log(p) for p in weights if p)

    # Occupation tests see a classical law on two words of the pure orbit.
    for theta in (0., pi/4, pi/2):
        amp = {(1, 0, 0): cos(theta)+.5j*sin(theta),
               (0, 1, 1): 1j*sqrt(3)*sin(theta)/2}
        law = {w: abs(a)**2 for w, a in amp.items()}
        marginal_sum = 0.
        for j in range(3):
            marginal = Counter()
            for w, p in law.items():
                marginal[w[j]] += p
            marginal_sum += entropy(marginal.values())
        u = .75*sin(theta)**2
        binary = entropy((u, 1-u))
        close(marginal_sum, 3*binary)  # joint entropy of the pure state is zero
        close(marginal_sum-entropy(law.values()), 2*binary)

    chi = (sqrt(1/6), 1j*sqrt(5/6))
    close((abs(chi[0])**2+1/3)/2, 1/4)
    close((abs(chi[1])**2+2/3)/2, 3/4)
    prob = (1 + abs(chi[0]-1j*chi[1])**2/2)/2
    close(prob, .75+sqrt(5)/12)
    check(prob > .5+sqrt(3)/4)
    # On the (100,011) plane apply (I ± Y)/2 to the input amplitudes.
    # Outside that plane the yes effect is the identity.
    def record(ensemble):
        post = []
        for weight, v in ensemble:
            a, b = v[4], v[3]
            for sign in (-1, 1):
                branch = v[:] if sign == 1 else [0.]*8
                branch[4] = (a-sign*1j*b)/2
                branch[3] = (b+sign*1j*a)/2
                post.append((weight, branch))
        return post

    def state(a, b):
        return [0., 0., 0., b, a, 0., 0., 0.]

    mixed = [(.5, state(*chi))]
    for word in (7, 2, 1):
        mixed.append((1/6, [int(i == word) for i in range(8)]))
    for ensemble, target in ((mixed, .25), ([(1., state(*chi))], .5),
                             ([(1., state(1/sqrt(2), 1/sqrt(2)))], .5)):
        post = record(ensemble)
        close(sum(w*sum(abs(a)**2 for a in v) for w, v in post), 1)
        close(sum(w*abs(v[3])**2 for w, v in post), target)
        before = sum(w*v[4].conjugate()*v[3] for w, v in ensemble)
        after = sum(w*v[4].conjugate()*v[3] for w, v in post)
        close(after, 1j*before.imag)
    print("Chapters 4 and 5 · occupation correlations and phase tests with partial support")


def ladder_and_spectrum():
    # Act on every occupied subset and add amplitudes for each distinct target.
    for k in range(1, 7):
        for n in range(k+1):
            raised = Counter()
            for word in combinations(range(k), n):
                for i in set(range(k)).difference(word):
                    raised[tuple(sorted(word+(i,)))] += 1
            if n == k:
                check(not raised)
            else:
                check(len(raised) == comb(k, n+1))
                for multiplicity in raised.values():
                    close(multiplicity / sqrt(comb(k, n)),
                          sqrt((n+1)*(k-n)) / sqrt(comb(k, n+1)))

    # Evaluate the joint event directly from the two amplitudes of (3.1).
    nu = 2*acosh(3/2)
    t = acos(-1/3)/nu
    for gap, contrast, cosine in ((nu, 2/3, -1/3), (2*nu, 2/7, -7/9)):
        p = (1+tanh(gap/2))/2
        a, b = (sqrt(q)*exp(1j*t*log(q)) for q in (p, 1-p))
        close(2*abs(a*b), contrast)
        close(cos(t*gap), cosine)
        close(abs(a+b)**2/2, 7/18)

    # A finite diagonal orbit with weights proportional to exp(level).
    # Compute the reduced coherence in time, then recover its Fourier
    # coefficients. Only pairs with matching exterior labels survive.
    levels = (0, 1, 3, 6)
    norm = sqrt(sum(exp(x).real for x in levels))
    samples = []
    for j in range(16):
        t = 2*pi*j/16
        v = [exp((.5+1j*t)*x)/norm for x in levels]
        samples.append(sum(v[i]*v[i+2].conjugate() for i in (0, 1)))
    for freq in range(-8, 8):
        coeff = sum(v*exp(-2j*pi*j*freq/16) for j, v in enumerate(samples))/16
        expected = {-3: exp(1.5), -5: exp(3.5)}.get(freq, 0)/norm**2
        close(coeff, expected)

    # On the X,Y block at critical damping, N = L + gamma I.
    # A source X/2 has zero direct Y reading, but N sends it into Y.
    for gamma in (1/2, 1., 2.):
        def generator(x, y):
            return -gamma*y, gamma*x-2*gamma*y
        def shifted(x, y):
            u, v = generator(x, y)
            return u+gamma*x, v+gamma*y
        for basis in ((1, 0), (0, 1)):
            check(shifted(*shifted(*basis)) == (0, 0))
        close(shifted(1, 0)[1], gamma)
        check(shifted(1, 1) == (0, 0))
        for z in (1., 2j, 1-1j):
            # In Pauli coordinates solve (z I - L)(x X + y Y) = X/2.
            y = gamma/(2*(z+gamma)**2)
            x = (z+2*gamma)*y/gamma
            u, v = generator(x, y)
            close(z*x-u, .5)
            close(z*y-v, 0)
            close(2*y, gamma/(z+gamma)**2)
            # X-Y annihilates the eigenvector X+Y, yet a simple pole remains.
            close(2*(x-y), 1/(z+gamma))
    print("Chapter 3 · full ladder, equal readings at distinct gaps, partial trace and both pole orders")


def recorded_extents():
    """Account for the two recorder acts on fixed and variable shell schedules."""
    tau = pi/log(3+2*sqrt(2))
    h = atanh(.5)
    hi = .75*h*h
    bound = 4*hi*(1-hi)/(1-2*hi)**2
    for power in (0, .5, 1):
        x = survival = 1.
        total = shell = squares = 0.
        for j in range(1, 4097):
            t = j**(-power)
            alpha = .75*sin(t*atanh(x/2))**2
            x *= 1-2*alpha
            survival *= 1-alpha
            shell += t
            squares += t*t
            total += t + 2*tau
        close(total, shell + 2*j*tau)
        check(survival >= (1+bound*squares)**(-.25))
        if power == 0:
            close(total, j*(1+2*tau))
        elif power == 1:
            # Sum 1/j^2 < 2 gives a uniform positive bound despite growing extent.
            check(squares < 2 and survival > (1+2*bound)**(-.25))
    print("Chapter 6 · total extent including recording on three schedules")


def survival_ratio(a, b, c):
    check(min(a, b, c) > 0)
    return None if b == c else log(a/b)/log(b/c)


def survival_contrast(a, b, c):
    return log(a) - 2*log(b) + log(c)


def survival_clocks():
    # Sample a single exponential in extent at rounds 1, 2 and 3.
    for rate in (.2, log(2), 1.5):
        for steps in ((1., 1., 1.), (1., .5, 1/3)):
            times = [sum(steps[:j]) for j in (1, 2, 3)]
            a, b, c = [.8*real_exp(-rate*t) for t in times]
            close(log(a/b)/steps[1], rate)
            close(log(b/c)/steps[2], rate)
            if steps[1] == steps[2]:
                close(survival_ratio(a, b, c), 1)
                close(survival_contrast(a, b, c), 0)
            else:
                close(survival_ratio(a, b, c), 3/2)
                close(survival_contrast(a, b, c), rate/6)
    print("Section 6.4 · equal and unequal clock intervals and the two measured rates")


def records():
    # No emission gives a flat law. Equal final readings make the ratio undefined.
    check(survival_ratio(1, 1, 1) is None)
    close(survival_contrast(1, 1, 1), 0)
    check(survival_ratio(1, .5, .5) is None)
    close(survival_ratio(.5, .25, .125), 1)
    # Branch amplitudes evolve with one common gap computed on the unread
    # state. Append the last bit to each history without collapsing prefixes.
    reference = None
    for shift in (0., .9, pi):
        weights = {"": 1.}
        for j in range(8):
            mu = sum(w*(.5 if not z.endswith('1') else -.5) for z, w in weights.items())
            theta = (.2 + .1*j)*atanh(mu)
            phase = exp(1j*(j+1)*shift)
            updated = {}
            for z, w in weights.items():
                bit = int(z.endswith('1'))
                inner = cos(theta) + 1j*(1-2*bit)*sin(theta)/2
                outer = 1j*sqrt(3)*sin(theta)*(phase if bit == 0 else phase.conjugate())/2
                updated[z+str(bit)] = w*abs(inner)**2
                updated[z+str(1-bit)] = w*abs(outer)**2
            weights = updated
            close(sum(weights.values()), 1)
        if reference is None:
            reference = weights
        for z in weights:
            close(weights[z], reference[z])
    intervals = (1, 2, 10, 100, 1000, 20000)
    sample_rounds = {q*m for q in intervals for m in (1, 2, 3)}
    for t in (.125, .5, 1.):
        h = atanh(.5)
        lo = 3*t*t*(sin(h)/h)**2/16
        hi = 3*t*t*h*h/4
        A, B = 4*lo, 4*hi*(1-hi)/(1-2*hi)**2
        x = surv = adjust = mean = 1.
        readings = {}
        for j in range(1, 60001):
            p = .75*sin(t*atanh(x/2))**2
            check(lo*x*x <= p <= hi*x*x)
            diff = 4*(p/(x*x))*(1-p)/(1-2*p)**2
            check(A <= diff <= B)
            x *= 1-2*p
            surv *= 1-p
            adjust *= 1+p*p/(1-2*p)
            mean += surv
            if j in sample_rounds:
                readings[j] = surv
                close(surv**2/x, adjust)
        for q in intervals:
            triple = (readings[q], readings[2*q], readings[3*q])
            check(survival_contrast(*triple) > 0)
            check(survival_ratio(*triple) > 1)
        if t == 1:
            close(60000*p, .25, 1e-4)
            close(mean/(60000*surv), 4/3, .001)
            close(survival_ratio(readings[20000], readings[40000], readings[60000]),
                  log(2)/log(1.5), .001)
    for p in (.05, .125, .25):
        from math import asin
        b, theta = 1-2*p, asin(sqrt(4*p/3))
        lower = theta*b/((1-b)*h)
        upper = 2*theta*b/(1-b)
        beta = -log(1-p)/log(1/b)
        total = 0.
        for j in range(1, 201):
            pulse = theta/atanh(b**(j-1)/2)
            total += pulse
            close(.75*sin(pulse*atanh(b**(j-1)/2))**2, p)
            check(lower*(b**-j-1)-1e-12 <= total <= upper*(b**-j-1)*(1+1e-12))
        close((1-p)**200 * (total/upper)**beta, 1, 1e-8)
    check(.25*(1-.75*sin(pi*log(15)/(2*log(3)))**2) > 1/16)
    print("Chapter 6 · 256 histories per phase schedule, finite bounds and survival comparisons")


def pairwise_account():
    # The fold has diagonal one-site reductions. Purity fixes the pair
    # entropies by complementation. Pinching all labels gives tau_3.
    words = {w: 1/6 for w in permutations(range(3))}
    mixture = {(1, 0, 0): .25, (0, 1, 1): .75}
    binary = marginal_entropy(mixture, 0, 1, 2)
    for law, pure, expected in ((mixture, False, (3*binary, 2*binary)),
                                (words, True, (3*log(3), 3*log(3))),
                                (words, False, (3*log(3/2), 3*log(3)-log(6)))):
        a, b, c = (marginal_entropy(law, j) for j in range(3))
        if pure:
            ab, ac, bc, abc = c, b, a, 0.
        else:
            ab, ac, bc = (marginal_entropy(law, i, j) for i, j in combinations(range(3), 2))
            abc = marginal_entropy(law, 0, 1, 2)
        pair_sum = (a+b-ab) + (a+c-ac) + (b+c-bc)
        total = a+b+c-abc
        close(pair_sum, expected[0])
        close(total, expected[1])
        close(pair_sum-total, (a+b-ab) - (ac+bc-c-abc))
    print("Section 7.3 · pairwise sum above, equal to and below total correlation")


def run():
    skew_pair()
    complementary_factors()
    pair_tests()
    folds()
    bridges()
    charge_channels()
    occupation_and_phase()
    ladder_and_spectrum()
    records()
    recorded_extents()
    survival_clocks()
    pairwise_account()


if __name__ == "__main__":
    run()

