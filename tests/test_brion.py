from clans import Clan
from permutations import Permutation
from signed import SignedPermutation
from stable.partitions import Partition
from stable.tableaux import nchoosek

def eftest(kk=10):
    def e(n):
        ans = 0
        for m in range(0, n + 1, 2):
            ans += nchoosek(n, m) * nchoosek(n - m, (n - m) // 2)
        return ans

    def o(n):
        ans = 0
        for m in range(1, n + 1, 2):
            ans += nchoosek(n, m) * nchoosek(n - m, (n - m) // 2)
        return ans

    def t(n):
        return e(n) + o(n)

    def exp_t(n):
        return len([w for w in SignedPermutation.involutions(n) if w.is_vexillary()])

    def exp_d1(n):
        return len([w for w in SignedPermutation.involutions(n, dtype=True) if w.is_vexillary() or w.star().is_vexillary()])

    def exp_d2(n):
        return len([w for w in SignedPermutation.involutions(n, dtype=True, twisted=True) if w.is_vexillary() or w.star().is_vexillary()])

    print(' t =', [t(n) for n in range(1, kk + 1)])
    print(' ? =', [exp_t(n) for n in range(1, kk + 1)])
    print('d1 =', [(2*e(n) - t(n-1)) for n in range(1, kk + 1)])
    print(' ? =', [exp_d1(n) for n in range(1, kk + 1)])
    print('d2 =', [(2*o(n) - t(n-1)) for n in range(1, kk + 1)])
    print(' ? =', [exp_d2(n) for n in range(1, kk + 1)])


def lambdaPartition(i, n):
    k = n - len(i)
    lam = tuple(k + a - b + 1 for (a, b) in enumerate(sorted(i)))
    tra = Partition.transpose(lam)
    return lam, tra


def vB(n):
    oneline = []
    for i in range(1, n +1):
        if i % 2 != 0 and i == n:
            oneline.append(-n)
        elif i % 2 != 0:
            oneline.append(-i - 1)
        else:
            oneline.append(-i + 1)
    return SignedPermutation(*oneline)


def print_vexillary(w):
    n = w.rank

    s = [i for i in range(1, n + 1) if w(i) < -i]
    s += s
    s += [i for i in range(1, n + 1) if w(i) == -i]
    s = list(reversed(sorted(s)))

    aset = set()
    bset = set()
    for i in range(1, 1 + len(s)):
        if i % 2 != 0:
            aset.add(s[i - 1])
        else:
            bset.add(s[i - 1])

    acomp = set(range(1, n + 1)) - aset
    bcomp = set(range(1, n + 1)) - bset

    ell = w.ell_zero()
    if ell % 2 == 0:
        iset = {n + 1 - a for a in aset} | {n + 1} | {n + 1 + b for b in bcomp}
        jset = {n + 1 - b for b in bset} | {n + a for a in acomp}
    else:
        iset = {n + 1 - a for a in aset} | {n + 1 + b for b in bcomp}
        jset = {n + 1 - a for a in aset} | {n + b for b in bcomp}
    
    print('w =', w)
    print()
    print('A =', aset) #, 'A^c =', acomp)
    print('B =', bset)#, 'B^c =', bcomp)
    print('I =', iset)
    print('J =', jset)
    print()
    print('lambda_I^{2n+1} =', lambdaPartition(iset, 2 * n + 1))
    print('lambda_J^{2n} =', lambdaPartition(jset, 2 * n))


def print_dvex(w, twist):
    n = w.rank

    if twist:
        w = SignedPermutation.s_i(0, n) * w

    s = [i for i in range(1, n + 1) if w(i) < -i]
    s += s
    s += [i for i in range(1, n + 1) if w(i) == -i]
    s = list(reversed(sorted(s)))

    aset = set()
    bset = set()
    for i in range(1, 1 + len(s)):
        if i % 2 != 0:
            aset.add(s[i - 1])
        else:
            bset.add(s[i - 1])

    acomp = set(range(1, n + 1)) - aset
    bcomp = set(range(1, n + 1)) - bset

    kset = {n + 1 - b for b in bset} | {n + a for a in acomp}
    lset = {n + 1 - a for a in aset} | {n + b for b in bcomp}

    print('w =', w)
    print()
    print('A =', aset) #, 'A^c =', acomp)
    print('B =', bset)#, 'B^c =', bcomp)
    print('L =', lset)
    print('K =', kset)
    print()
    print('lambda_K^{2n} =', lambdaPartition(kset, 2 * n))
    print('lambda_L^{2n} =', lambdaPartition(lset, 2 * n))


def test(slow=False):
    do_test_DIII(1)
    do_test_DIII(2)
    do_test_DIII(3)
    do_test_DIII(4)
    do_test_DIII(5)
    do_test_DIII(6)

    do_test_DII(1)
    do_test_DII(2)
    do_test_DII(3)
    do_test_DII(4)
    do_test_DII(5)
    do_test_DII(6)

    do_test_DI(1)
    do_test_DI(2)
    do_test_DI(3)
    do_test_DI(4)
    do_test_DI(5)
    do_test_DI(6)

    do_test_CII(1)
    do_test_CII(2)
    do_test_CII(3)
    do_test_CII(4)
    do_test_CII(5)
    do_test_CII(6)

    do_test_CI(1)
    do_test_CI(2)
    do_test_CI(3)
    do_test_CI(4)
    do_test_CI(5)

    do_test_BI(1)
    do_test_BI(2)
    do_test_BI(3)
    do_test_BI(4)
    do_test_BI(5)

    do_test_AIII(1)
    do_test_AIII(2)
    do_test_AIII(3)
    do_test_AIII(4)
    do_test_AIII(5)

    do_test_AII(1)
    do_test_AII(3)
    do_test_AII(5)
    do_test_AII(7)

    do_test_AI(1)
    do_test_AI(2)
    do_test_AI(3)
    do_test_AI(4)
    do_test_AI(5)
    do_test_AI(6)

    if slow:
        do_test_AI(7)
        do_test_AI(8)

        do_test_AII(9)
        do_test_AII(11)
        
        do_test_AIII(6)
        do_test_AIII(7)

        do_test_BI(6)
        do_test_BI(7)

        do_test_CI(6)
        do_test_CI(7)

        do_test_CII(6)
        do_test_CII(7)

        do_test_DI(7)
        do_test_DI(8)

        do_test_DII(7)
        do_test_DII(8)

        do_test_DIII(7)
        do_test_DIII(8)


def inv(w):
    ans = 0
    for i in range(len(w)):
        for j in range(i + 1, len(w)):
            if w[i] > w[j]:
                ans += 1
    return ans


def neg(w):
    return len([a for a in w if a < 0])


def precsim(k, n):
    def span(w):
        o = [w(i) for i in range(1, n + 1)]
        for i in range(k, len(o) - 2):
            b, c, a = o[i:i + 3]
            if a < b < c:
                new_o = o[:i] + [c, a, b] + o[i + 3:]
                yield w.__class__(*new_o)
    return span


def precsim_AIII(k, n):
    def span(w):
        o = [w(i) for i in range(1, n + 1)]
        for i in range(len(o) - 1):
            j = len(o) - 1 - i
            if (j - 2) - (i + 1) >= k:
                a1, b1, b2, a2 = o[i], o[i + 1], o[j - 1], o[j]
                if a1 < b1 and a2 < b2:
                    new_o = o[:i] + [b1, a1] + o[i + 2:j - 1] + [a2, b2] + o[j + 1:]
                    yield w.__class__(*new_o)
    return span


def approx_D(k, n):
    def span(w):
        o = [w(i) for i in range(1, n + 1)]
        if k == 0 and len(o) >= 3:
            b, c, a = o[:3]
            if a < -b < c:
                new_o = [-c, a, -b] + o[3:]
                yield w.__class__(*new_o)

            # neg_c, a, neg_b = o[:3]
            # c = -neg_c
            # b = -neg_b
            # if a < -b < c:
            #     new_o = [b, c, a] + o[3:]
            #     yield w.__class__(*new_o)

        elif k > 0 and len(o) > k:
            b, a = o[0], o[k]
            if abs(a) < abs(b) and a > 0:
                new_o = [-b] + o[1:k] + [-a] + o[k + 1:]
                yield w.__class__(*new_o)
    return span


def extend_D(n):
    def span(w):
        o = [w(i) for i in range(1, n + 1)]
        for i in range(n - 2):
            for j in range(i + 2, n - 2):
                a, b, c, d = o[i], -o[i + 1], o[j], -o[j + 1]
                if abs(a) < b < c < d and all(abs(o[k]) <= b for k in range(j)):
                    new_o = o[:i] + [a, -d] + o[i + 2:j] + [b, -c] + o[j + 2:]
                    yield w.__class__(*new_o)
    return span


def es(w):
    o = list(w.oneline)
    c = len([a for a in o if a < 0])
    if c % 2 != 0:
        w = w.__class__(*([-o[0]] + o[1:]))
    return w


def precapprox(k, n):
    def span(w):
        o = [w(i) for i in range(1, n + 1)]
        for i in range(k, len(o) - 3, 2):
            b, c, a, d = o[i:i + 4]
            if a < b < c < d:
                new_o = o[:i] + [a, d, b, c] + o[i + 4:]
                yield w.__class__(*new_o)
    return span


def transitive_closure(*args):
    def span(w):
        for spanner in args:
            for v in spanner(w):
                yield v
    return span


def do_test_AI(rank):
    print('testing AI, rank =', rank)
    gamma_set = set(Permutation.involutions(rank + 1))
    invol_set = gamma_set
    rs_fn = lambda x: x
    brion_fn = lambda z: {w.inverse() for w in z.get_atoms()}
    extended_brion_fn = brion_fn
    matchings_fn = lambda z: {()}
    shape_fn = lambda w: ()
    is_aligned_fn = lambda gamma, m: True
    generator_fn = lambda z, m: z.get_max_atom().inverse()
    span_fn = precsim(0, rank + 1)
    degree_fn = lambda z: (z.length() + z.absolute_involution_length()) // 2
    ndes_fn = lambda w: w.get_nested_descents()
    do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, None, degree_fn, ndes_fn)

def do_test_AII(rank):
    print('testing AII, rank =', rank)
    assert rank % 2 != 0
    gamma_set = set(Permutation.fpf_involutions(rank + 1))
    invol_set = gamma_set
    rs_fn = lambda x: x
    brion_fn = lambda z: {w.inverse() for w in z.get_fpf_atoms()}
    extended_brion_fn = brion_fn
    matchings_fn = lambda z: {()}
    shape_fn = lambda w: ()
    is_aligned_fn = lambda gamma, m: True
    generator_fn = lambda z, m: z.get_max_fpf_atom().inverse()
    span_fn = precapprox(0, rank + 1)
    degree_fn = lambda z: (z.length() - z.absolute_involution_length()) // 2
    
    y = Permutation()
    for a in range(1, rank, 2):
        y *= Permutation.s_i(a)
        
    ndes_fn = lambda w: w.get_nested_descents(y)
    do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, None, degree_fn, ndes_fn)


def do_test_AIII(rank):
    n = rank + 1
    twisted = set(Permutation.twisted_involutions(n))

    print('testing AIII, rank =', rank)
    for p in range(n + 1):
        q = n - p
        k = abs(p - q)
        print('  ', 'p =', p, 'q =', q)
        
        gamma_set = set(Clan.all_a(p, q))
        invol_set = {z for z in twisted if len(z.twisted_fixed_points(n)) >= k}
        rs_fn = lambda gamma: gamma.richardson_springer_involution()
        brion_fn = lambda gamma: {w.inverse() for w in gamma.get_atoms()}
        extended_brion_fn = lambda z: {w.inverse() for w in z.get_twisted_atoms(n, offset=k)}
        
        base = lambda z: z.twisted_fixed_points(n)
        triv = lambda m: len([(a, b) for (a, b) in m if a + b == 0])
        matchings_fn = lambda z: {m for m in Permutation.ncsp_matchings(base(z)) if triv(m) == k}
        
        shape_fn = lambda w: tuple(sorted(w.inverse().twisted_shape(n, k)))
        is_aligned_fn = lambda gamma, m: gamma.is_aligned(m)
        generator_fn = lambda z, m: z.get_min_twisted_atom(n, m).inverse()
        span_fn = precsim_AIII(k, n)
        
        w0 = Permutation.longest_element(n)
        def degree_fn(z):
            assert (2 * z.length() - 2 * (w0*z).absolute_involution_length() + (n - k**2)) % 4 == 0
            return (2 * z.length() - 2 * (w0*z).absolute_involution_length() + (n - k**2)) // 4

        i = (n - k) // 2
        j = (n + k) // 2 + 1
        y = Permutation()
        for a in range(i + 1, n // 2 + 1 - i):
            y *= Permutation.t_ij(i + a, j - a)
        
        def ndes_fn(w):
            return w.get_nested_descents(y, twisted=n)

        do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, None, degree_fn, ndes_fn)


def nest(o):
    ndes = []
    while True:
        i = [i for i in range(len(o) - 1) if o[i] > o[i + 1]]
        if len(i) == 0:
            break
        i = i[0]
        ndes.append((o[i], o[i + 1]))
        o = o[:i] + o[i + 2:]
    nres = o
    return ndes, nres


def ncyc_d(o, twisted):
    if twisted and len(o) > 0:
        a = -abs(o[0])
        ans = [(a, a)]
        o = o[1:]
    else:
        ans = []
    while True:
        if len(o) >= 2 and abs(o[0]) > o[1]:
            ans.append((abs(o[0]), o[1]))
            o = o[2:]
        else:
            i = [i for i in range(len(o) - 1) if o[i] > o[i + 1]]
            if len(i) == 0:
                break
            i = i[0]
            ans.append((abs(o[i]), o[i + 1]))
            o = o[:i] + o[i + 2:]
    for a in o:
        ans.append((abs(a), a))
    return sorted(ans, key=lambda pair: pair[0])


def cyc_pm(z, m, n):
    ans = [(a, b) for a in range(-n, n + 1) for b in range(1, n + 1) if a != 0 and (abs(a) < z(a) == b or a == z(a) == b)]
    ans += [(-b, a) for (a, b) in m if 0 < a < b]
    return sorted(ans, key=lambda pair: pair[1])


def desword(p):
    ans = []
    for a, b in p:
        if abs(a) == abs(b):
            ans.append(max(a, b))
        else:
            ans += [max(a, b), min(a, b)]
    return ans


def ascword(p):
    ans = []
    for a, b in p:
        if a == b:
            ans.append(a)
        else:
            ans += [min(a, b), max(a, b)]
    return ans


def do_test_BI(rank):
    n = rank
    invol = set(SignedPermutation.involutions(n))

    print('testing BI, rank =', rank)
    for p in range(2 * n + 2):
        q = 2 * n + 1 - p
        k = (abs(p - q) - 1) // 2
        print('  ', 'p =', p, 'q =', q)
        
        gamma_set = {Clan(oneline, Clan.TYPE_B) for oneline in Clan.symmetric_clans(p, q)}
        invol_set = {z for z in invol if len(z.neg()) >= k}
        rs_fn = lambda gamma: gamma.richardson_springer_involution()
        brion_fn = lambda gamma: {w.inverse() for w in gamma.get_atoms()}
        extended_brion_fn = lambda z: {w.inverse() for w in z.get_atoms(offset=k)}
        
        base = lambda z: [i for i in range(1, n + 1) if z(i) == -i]
        triv = lambda m: len([(a, b) for (a, b) in m if a + b == 0])
        matchings_fn = lambda z: {m for m in Permutation.ncsp_matchings(base(z)) if triv(m) >= k}
        
        def shape_fn(w):
            ans = []
            o = [w(i) for i in range(1, n + 1)]
            ndes, nres = nest(o[k:])
            for (a, b) in ndes:
                if 0 < a < -b:
                    ans.append((a, -b))
                    ans.append((b, -a))
            for a in nres:
                if a < 0:
                    ans.append((a, -a))
            for a in o[:k]:
                b = abs(a)
                ans.append((-b, b))
            return tuple(sorted(ans))

        is_aligned_fn = lambda gamma, m: gamma.is_aligned(m)
        
        def generator_fn(z, m):
            c = sorted([b for (a, b) in m if a + b == 0], reverse=True)
            u = list(reversed(c[:k])) + [-b for b in c[k:]]
            v = desword(cyc_pm(z, m, n))
            return SignedPermutation(*(u + v))

        span_fn = precsim(k, n)
        def degree_fn(z):
            assert (z.length() + z.absolute_involution_length() - k * (k + 1)) % 2 == 0
            return (z.length() + z.absolute_involution_length() - k * (k + 1)) // 2

        y = SignedPermutation(*([-i for i in range(1, k + 1)] + [i for i in range(k + 1, n + 1)]))
        
        def ndes_fn(w):
            return w.get_nested_descents(y)

        do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, None, degree_fn, ndes_fn)


def do_test_CI(rank):
    n = rank
    print('testing CI, rank =', rank)

    gamma_set = set(Clan.all_c1(n))
    invol_set = set(SignedPermutation.involutions(n))
    rs_fn = lambda gamma: gamma.richardson_springer_involution()
    brion_fn = lambda gamma: {w.inverse() for w in gamma.get_atoms()}
    extended_brion_fn = lambda z: {w.inverse() for w in z.get_atoms()}
    
    base = lambda z: [i for i in range(1, n + 1) if z(i) == -i]
    matchings_fn = lambda z: set(Permutation.ncsp_matchings(base(z)))
    
    def shape_fn(w):
        ans = []
        o = [w(i) for i in range(1, n + 1)]
        ndes, nres = nest(o)
        for (a, b) in ndes:
            if 0 < a < -b:
                ans.append((a, -b))
                ans.append((b, -a))
        for a in nres:
            if a < 0:
                ans.append((a, -a))
        return tuple(sorted(ans))

    is_aligned_fn = lambda gamma, m: gamma.is_aligned(m)
    
    def generator_fn(z, m):
        c = sorted([b for (a, b) in m if a + b == 0], reverse=True)
        u = [-b for b in c]
        v = desword(cyc_pm(z, m, n))
        return SignedPermutation(*(u + v))

    span_fn = precsim(0, n)
    def degree_fn(z):
        assert (z.length() + z.absolute_involution_length()) % 2 == 0
        return (z.length() + z.absolute_involution_length()) // 2

    def ndes_fn(w):
        return w.get_nested_descents()

    do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, None, degree_fn, ndes_fn)


def do_test_CII(rank):
    n = rank
    invol = set(SignedPermutation.fpf_involutions(n))

    print('testing CII, rank =', rank)
    for p in range(0, 2 * n + 1, 2):
        q = 2 * n - p
        k = abs(p - q) // 2
        print('  ', 'p =', p, 'q =', q)
        
        gamma_set = {Clan(oneline, Clan.TYPE_C2) for oneline in Clan.symmetric_clans(p, q, disallow_negations=True)}
        invol_set = {z for z in invol if len(z.neg()) >= k}
        rs_fn = lambda gamma: gamma.richardson_springer_involution()
        brion_fn = lambda gamma: {w.inverse() for w in gamma.get_atoms()}
        extended_brion_fn = lambda z: {w.inverse() for w in z.get_fpf_atoms(offset=k)}
        
        base = lambda z: [i for i in range(1, n + 1) if z(i) == -i]
        triv = lambda m: len([(a, b) for (a, b) in m if a + b == 0])
        matchings_fn = lambda z: {m for m in Permutation.ncsp_matchings(base(z)) if triv(m) == k}
        
        shape_fn = shape_CII(p, q)
        is_aligned_fn = lambda gamma, m: gamma.is_aligned(m)
        
        def generator_fn(z, m):
            c = sorted([b for (a, b) in m if a + b == 0])
            u = c
            v = ascword(cyc_pm(z, m, n))
            return SignedPermutation(*(u + v))

        span_fn = precapprox(k, n)
        def degree_fn(z):
            assert (z.length() + z.absolute_involution_length() - k**2 - n) % 2 == 0
            return (z.length() + z.absolute_involution_length() - k**2 - n) // 2

        y = SignedPermutation(*([-i for i in range(1, k + 1)] + [i - (-1)**(i - k) for i in range(k + 1, n + 1)]))
        
        def ndes_fn(w):
            return w.get_nested_descents(y)

        do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, None, degree_fn, ndes_fn)


def shape_CII(p, q):
    n = (p + q) // 2
    k = abs(p - q) // 2

    def ansfn(w):
        ans = []
        o = [w(i) for i in range(1, n + 1)]
        for a in o[:k]:
            b = abs(a)
            ans.append((-b, b))
        o = o[k:]
        while o:
            b, c = o[:2]
            if 0 < c < -b:
                ans.append((c, -b))
                ans.append((b, -c))
            o = o[2:]
        return tuple(sorted(ans))

    return ansfn


def do_test_DI(rank):
    n = rank
    invol = set(SignedPermutation.involutions(n, dtype=True, twisted=False))

    print('testing DI, rank =', rank)
    for p in range(2 * n + 1):
        if (p + n) % 2 != 0:
            continue
        q = 2 * n - p
        k = abs(p - q) // 2
        print('  ', 'p =', p, 'q =', q)
        
        gamma_set = {Clan(oneline, Clan.TYPE_D1 if p % 2 == 0 else Clan.TYPE_D2) for oneline in Clan.symmetric_clans(p, q)}
        invol_set = {z for z in invol if len(z.neg()) >= k}
        rs_fn = lambda gamma: gamma.richardson_springer_involution()
        brion_fn = lambda gamma: {w.inverse() for w in gamma.get_atoms()}
        extended_brion_fn = lambda z: {w.inverse() for w in z.get_atoms_d(twisted=False, offset=k)}
        
        base = lambda z: [i for i in range(1, n + 1) if z(i) == -i]
        triv = lambda m: len([(a, b) for (a, b) in m if a + b == 0])
        matchings_fn = lambda z: {m for m in Permutation.ncsp_matchings(base(z)) if triv(m) == k}
        
        def shape_fn(w):
            ans = []
            o = [w(i) for i in range(1, n + 1)]
            ndes, nres = nest(o[k:])
            for (a, b) in ndes:
                if 0 < abs(a) < -b:
                    ans.append((abs(a), -b))
                    ans.append((b, -abs(a)))
            for a in o[:k]:
                b = abs(a)
                ans.append((-b, b))
            ans = tuple(sorted(ans))
            if k == 0:
                z = SignedPermutation.identity(n)
                bns = [] 
                word = reversed(w.get_reduced_word(dtype=True))
                u = w
                for i in word:
                    s = SignedPermutation.ds_i(i, n)
                    u = u * s
                    if i == -1 and z(1) == 2:
                        (a, b) = tuple(sorted([abs(u(-1)), abs(u(2))]))
                        bns.append((a, b))
                        bns.append((-b, -a))
                    elif i > 0 and z(-i) == i + 1:
                        (a, b) = tuple(sorted([abs(u(i)), abs(u(i + 1))]))
                        bns.append((a, b))
                        bns.append((-b, -a))
                    z = s.dtype_demazure(z.dtype_demazure(s))
                bns = tuple(sorted(bns))
                # print(w, ans, bns)
                assert ans == bns
            return ans

        is_aligned_fn = lambda gamma, m: gamma.is_aligned(m)
        
        def generator_fn(z, m):
            c = sorted([b for (a, b) in m if a + b == 0])
            u = c
            v = desword(cyc_pm(z, m, n))
            ans = es(SignedPermutation(*(u + v)))
            if k == 0:
                ncyc = ncyc_d(list(ans.oneline), False)
                expected = es(SignedPermutation(*desword(ncyc)))
                if ans != expected:
                    print('actual =', ans)
                    print()
                    print(ncyc)
                    print()
                    print('expect =', expected)
                assert ans == expected
            return ans

        span_fn = transitive_closure(precsim(k, n), approx_D(k, n))
        
        def rk(w, addoffset=False):
            o = [w(i) for i in range(1, n + 1)]
            ndes, nres = nest(o[k:])
            
            while len(nres) >= 2 and nres[0] < 0:
                if -nres[0] > nres[1]:
                    ndes += [(nres[0], nres[1])]
                nres = nres[2:]
            
            right = {a for (b, a) in ndes}
            left = set(o[k:]) - right

            w_right = [a for a in o if a in right]
            w_half = [a for a in o if a in left]
            w_left = [-a for a in reversed(o) if a in left] + [a for a in o if a in left]

            diff = inv(w_left) - neg(w_half)
            assert diff % 2 == 0
            return diff // 2 - inv(w_right) + (0 if k == 0 else neg(o[k:]))
        
        rank_fn = lambda w: rk(w)
        def degree_fn(z):
            assert (z.dlength() + z.absolute_involution_length() - k**2) % 2 == 0
            return (z.dlength() + z.absolute_involution_length() - k**2) // 2

        y = SignedPermutation(*([-i for i in range(1, k + 1)] + [i for i in range(k + 1, n + 1)]))
        
        def ndes_fn(w):
            return w.get_nested_descents(y, dtype=True, twisted=False)

        do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, rank_fn, degree_fn, ndes_fn)

        # def minimal_gen(z):
        #     m = []
        #     b = base(z)
        #     while len(b) > 1:
        #         p, q = b[:2]
        #         m += [(p, q), (-q, -p)]
        #         b = b[2:]
        #     m = tuple(sorted(m))
        #     return generator_fn(z, m)
            
        # if k == 0:
        #     for z in invol_set:
        #         rank_fn = lambda w: rk(w, True) - rk(generator_fn(z, shape_fn(w)))
        #         for w in extended_brion_fn(z):
        #             span_test(w, extend_D(n), rank_fn)


def do_test_DII(rank):
    n = rank
    t = SignedPermutation.s_i(0, n)
    invol = set(SignedPermutation.involutions(n, dtype=True, twisted=True))

    print('testing DII, rank =', rank)
    for p in range(2 * n + 1):
        if (p + n) % 2 == 0:
            continue
        q = 2 * n - p
        k = abs(p - q) // 2
        print('  ', 'p =', p, 'q =', q)
        
        gamma_set = {Clan(oneline, Clan.TYPE_D1 if p % 2 == 0 else Clan.TYPE_D2) for oneline in Clan.symmetric_clans(p, q)}
        invol_set = {z for z in invol if len((t * z).neg()) >= k}
        rs_fn = lambda gamma: gamma.richardson_springer_involution()
        brion_fn = lambda gamma: {w.inverse() for w in gamma.get_atoms()}
        extended_brion_fn = lambda z: {w.inverse() for w in z.get_atoms_d(twisted=True, offset=k)}
        
        embed_z = lambda z: SignedPermutation(*((t * z).oneline + (-n - 1,)))
        embed_w = lambda w: SignedPermutation(*(w.oneline[:k] + (n + 1,) + w.oneline[k:]))
        for z in invol_set:
            upz = embed_z(z)
            atoms = {embed_w(w) for w in extended_brion_fn(z)}
            btoms = {w.inverse() for w in upz.get_atoms_d(twisted=False, offset=k + 1) if w.inverse()(k + 1) == n + 1}
            assert atoms == btoms

        base = lambda z: [i for i in range(1, n + 1) if (t * z)(i) == -i]
        triv = lambda m: len([(a, b) for (a, b) in m if a + b == 0])
        matchings_fn = lambda z: {m for m in Permutation.ncsp_matchings(base(z)) if triv(m) == k}
        
        def shape_fn(w):
            ans = []
            o = [w(i) for i in range(1, n + 1)]
            ndes, nres = nest(o[k:])
            for (a, b) in ndes:
                if 0 < abs(a) < -b:
                    ans.append((abs(a), -b))
                    ans.append((b, -abs(a)))
            for a in o[:k]:
                b = abs(a)
                ans.append((-b, b))
            return tuple(sorted(ans))

        is_aligned_fn = lambda gamma, m: gamma.is_aligned(m)
        
        def generator_fn(z, m):
            c = sorted([b for (a, b) in m if a + b == 0])
            u = c
            v = desword(cyc_pm(t * z, m, n))
            ans = es(SignedPermutation(*(u + v)))
            if k == 1:
                ncyc = ncyc_d(list(ans.oneline), True)
                expected = es(SignedPermutation(*desword(ncyc)))
                if ans != expected:
                    print('actual =', ans)
                    print()
                    print(ncyc)
                    print()
                    print('expect =', expected)
                assert ans == expected
            return ans

        span_fn = transitive_closure(precsim(k, n), approx_D(k, n))
        
        def rank_fn(w):
            o = [w(i) for i in range(1, n + 1)]
            ndes, nres = nest(o[k:])
            
            while len(nres) >= 2 and nres[0] < 0:
                if -nres[0] > nres[1]:
                    ndes += [(nres[0], nres[1])]
                nres = nres[2:]
            
            right = {a for (b, a) in ndes}
            left = set(o[k:]) - right

            w_right = [a for a in o if a in right]
            w_half = [a for a in o if a in left]
            w_left = [-a for a in reversed(o) if a in left] + [a for a in o if a in left]

            diff = inv(w_left) - neg(w_half)
            assert diff % 2 == 0
            return diff // 2 - inv(w_right) + neg(o[k:])
        
        def degree_fn(z):
            assert (z.dlength() + (t*z).absolute_involution_length() - k**2) % 2 == 0
            return (z.dlength() + (t*z).absolute_involution_length() - k**2) // 2

        y = SignedPermutation(*([1] + [-i for i in range(2, k + 1)] + [i for i in range(k + 1, n + 1)]))
        
        def ndes_fn(w):
            return w.get_nested_descents(y, dtype=True, twisted=True)

        do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, rank_fn, degree_fn, ndes_fn)


def do_test_DIII(rank):
    n = rank
    t = SignedPermutation.s_i(0, n)
    
    if n % 2 == 0:
        invol = {
            z for z in SignedPermutation.fpf_involutions(n)
            if z.is_even_signed()
            and (len(z.neg()) > 0 or z.ell_zero() % 4 == 0)
        }
    else:
        invol = {
            t * z for z in SignedPermutation.fpf_involutions(n)
            if not z.is_even_signed()
        }

    print('testing DIII, rank =', rank)

    gamma_set = set(Clan.all_d3(n))
    invol_set = invol
    rs_fn = lambda gamma: gamma.richardson_springer_involution()
    brion_fn = lambda gamma: {w.inverse() for w in gamma.get_atoms()}
    extended_brion_fn = lambda z: {w.inverse() for w in z.get_fpf_atoms_d()}

    def shape_fn(w):
        n = len(w.oneline)
        ans = []
        o = [w(i) for i in range(1, n + 1)]
        if n % 2 != 0:
            a = abs(o[0])
            ans.append((-a, a))
            o = o[1:]
        while o:
            b, c = o[:2]
            assert b < c
            if c < -b:
                if 0 < c:
                    ans.append((c, -b))
                    ans.append((b, -c))
                else:
                    ans.append((c, -c))
                    ans.append((b, -b))
            o = o[2:]
        return tuple(sorted(ans))

    if n % 2 != 0:
        embed_z = lambda z: SignedPermutation(*((t * z).oneline + (-n - 1,)))
        embed_w = lambda w: SignedPermutation(*((-n - 1, -w(1)) + w.oneline[1:]))
        for z in invol_set:
            upz = embed_z(z)
            atoms = {embed_w(w) for w in extended_brion_fn(z)}
            btoms = {w.inverse() for w in upz.get_fpf_atoms_d() if w.inverse()(1) == -n - 1}
            #print(z)
            #for w in extended_brion_fn(z):
            #    print('  ', w, shape_fn(w), embed_w(w), shape_fn(embed_w(w)))
            #    input('\n')
            assert atoms == btoms

    base = lambda z: [i for i in range(1, n + 1) if (t * z if n % 2 != 0 else z)(i) == -i]
    triv = lambda m: len([(a, b) for (a, b) in m if a + b == 0])
    
    def matchings_fn(z):
        if n % 2 != 0:
            return {m for m in Permutation.ncsp_matchings(base(z))}
        else:
            return {m for m in Permutation.ncsp_matchings(base(z)) if triv(m) % 4 == z.ell_zero() % 4}

    is_aligned_fn = lambda gamma, m: gamma.is_aligned(m)
    
    def generator_fn(z, m):
        c = sorted([b for (a, b) in m if a + b == 0])
        u = [-b for b in reversed(c)]
        v = ascword(cyc_pm(z if n % 2 == 0 else (t * z), m, n))
        ans = SignedPermutation(*(u + v))
        assert (ans == es(ans)) or (n % 2 != 0)
        return es(ans)

    span_fn = precapprox(0 if n % 2 == 0 else 1, n)
    def degree_fn(z):
        assert (z.dlength() + (z if n % 2 == 0 else t * z).absolute_involution_length() - z.rank) % 2 ==0
        return (z.dlength() + (z if n % 2 == 0 else t * z).absolute_involution_length() - z.rank) // 2

    y = SignedPermutation.identity(n)
    for i in range(1, n, 2):
        y *= SignedPermutation.s_i(i + (1 if n % 2 != 0 else 0), n)
    
    def ndes_fn(w):
        return w.get_nested_descents(y, dtype=True, twisted=n % 2 == 1)

    do_generic_test(gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, matchings_fn, shape_fn, is_aligned_fn, generator_fn, span_fn, None, degree_fn, ndes_fn)


def span_test(generator, preorder_fn, rank_fn):
    ans = set()
    add = {generator}
    while add:
        newadd = set()
        for g in add:
            if g not in ans:
                ans.add(g)
                for h in preorder_fn(g):
                    if rank_fn is not None:
                        if rank_fn(g) + 1 != rank_fn(h):
                            print(g, rank_fn(g), h, rank_fn(h))
                            input('')
                        assert rank_fn(g) + 1 == rank_fn(h)
                    if h not in ans or add:
                        newadd.add(h)
        add = newadd
    return ans


def do_generic_test(
        gamma_set, invol_set, rs_fn, brion_fn, extended_brion_fn, 
        matchings_fn, shape_fn, is_aligned_fn, 
        generator_fn, preorder_fn, rank_fn, degree_fn, ndes_fn):
    expected_invol = {rs_fn(gamma) for gamma in gamma_set}
    assert expected_invol == invol_set

    matchings = {}
    for z in invol_set:
        extended_brion = extended_brion_fn(z)

        expected_matchings = set(matchings_fn(z))
        actual_matchings = {shape_fn(w) for w in extended_brion}
        assert expected_matchings == actual_matchings
    
        matchings[z] = {m: set() for m in actual_matchings}
        shape_to_ndes = {}
        ndes_to_shape = {}

        for w in extended_brion:
            m = shape_fn(w)
            d = ndes_fn(w)
            matchings[z][m].add(w)

            if m not in shape_to_ndes:
                shape_to_ndes[m] = d
            else:
                assert shape_to_ndes[m] == d
            if d not in ndes_to_shape:
                ndes_to_shape[d] = m
            else:
                assert ndes_to_shape[d] == m

        for m in matchings[z]:
            gen = generator_fn(z, m)
            expected_block = span_test(gen, preorder_fn, rank_fn)
            actual_block = matchings[z][m]
            assert expected_block == actual_block

    for gamma in gamma_set:
        z = rs_fn(gamma)
        expected_brion = set()
        for m in matchings[z]:
            if is_aligned_fn(gamma, m):
                expected_brion |= matchings[z][m]
        actual_brion = brion_fn(gamma)
        assert expected_brion == actual_brion
        assert all((gamma.weyl_group_length(w) if type(gamma) == Clan else w.length()) == degree_fn(z) for w in actual_brion)


def dcompare(n):
    f = lambda w: SignedPermutation(*((SignedPermutation.s_i(0, n) * w).oneline + (-n - 1,)))
    a = list(SignedPermutation.involutions(n,dtype=True,twisted=True))
    rho = lambda w, b: w.involution_length(dtype=True, twisted=b)
    for w in a:
        print(-w.dlength() + f(w).dlength(), -rho(w, True) + rho(f(w), False), -(SignedPermutation.s_i(0, n) * w).absolute_involution_length() + f(w).absolute_involution_length())

