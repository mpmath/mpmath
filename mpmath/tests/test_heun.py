"""Tests for the general Heun function heung.

The HL_* and SECOND_* reference values use alpha = 1/2, beta = 3/4,
gamma = 2/3, delta = 4/5. They were computed with SageMath 10.10 and
ore_algebra (https://github.com/mkauers/ore_algebra) at commit
a9bce94221c11ae142a0e95e26baa8987783d246. Its numerical_solution continues
a solution of the Heun operator along the straight segment from 0 to z and
returns a rigorous complex ball enclosure. The initial vector v holds the
coefficients of the solution in the local basis [1, z**(1/3)] at the origin.
So v = [1, 0] selects the solution with leading term 1, which is heung, and
v = [0, 1] selects the solution with leading term z**(1 - gamma),
here z**(1/3). The SECOND_* values are that second solution, which heung
gives through the companion formula of DLMF 31.3.5. The enclosure radii are
below 1e-100, and the strings are the midpoints rounded to 35 decimal places.
The Sage script above the constants reproduces all the reference values.

Value checks build inputs from integer ratios, which round the exact
reference input at the tested precision. A decimal float would stay a 53-bit
value at every precision.
"""

import pytest

from mpmath import fp, heung, inf, mp, mpc, mpf, nan, sqrt

# Sage script for the HL_*, SECOND_* and LARGE_D_VALUE values. Run it with
# Sage, making sure ore_algebra's src directory is in PYTHONPATH.
#
#     from ore_algebra import DifferentialOperators
#
#     K.<j> = QuadraticField(-1, embedding=I)
#     A, x, D = DifferentialOperators(K)
#
#     def heun(a, q, alpha, beta, gamma, delta, z, v):
#         eps = 1 + alpha + beta - gamma - delta
#         L = (x*(x-1)*(x-a)*D^2
#              + (gamma*(x-1)*(x-a) + delta*x*(x-a) + eps*x*(x-1))*D
#              + alpha*beta*x - q)
#         return L.numerical_solution(v, [0, z], eps=10^-100)
#
#     p = (1/2, 3/4, 2/3, 4/5)
#     H, S = [1, 0], [0, 1]
#     print('HL_REAL_A_Z1', heun(2, 1/3, *p, 1/4, H))
#     print('SECOND_REAL_A_Z2', heun(2, 1/3, *p, (1+j)/4, S))
#     print('HL_REAL_A_Z3', heun(2, 1/3, *p, (5+j)/4, H))
#     print('SECOND_REAL_A_Z3', heun(2, 1/3, *p, (5+j)/4, S))
#     print('HL_COMPLEX_A_Z3', heun(1/2 + j/3, 1/3 - j/6, *p, (5+j)/4, H))
#     print('SECOND_COMPLEX_A_Z3', heun(1/2 + j/3, 1/3 - j/6, *p, (5+j)/4, S))
#     print('LARGE_D_VALUE',
#           heun(2, 1/3, 1/2, 3/4, 2/3, 30, 3/2 + j/16, H))

# heung(2, 1/3, 1/2, 3/4, 2/3, 4/5, 1/4)
HL_REAL_A_Z1 = ('1.07141704293306409080371224895332148', '0')
# Second solution at (2, 1/3, 1/2, 3/4, 2/3, 4/5, (1 + i)/4)
SECOND_REAL_A_Z2 = ('0.72456755998404172628933645189711678', '0.29715591749708703088553718789987941')
# heung(2, 1/3, 1/2, 3/4, 2/3, 4/5, (5 + i)/4)
HL_REAL_A_Z3 = ('1.38220981766075651657980157047423786', '0.54114764731791657170019805659081215')
# Second solution at (2, 1/3, 1/2, 3/4, 2/3, 4/5, (5 + i)/4)
SECOND_REAL_A_Z3 = ('1.58450926086134133694131211850893282', '1.39437717856353592467400758045977913')
# heung(1/2 + i/3, 1/3 - i/6, 1/2, 3/4, 2/3, 4/5, (5 + i)/4)
HL_COMPLEX_A_Z3 = ('-0.60828177744517820856174827377769171', '-2.12603960450399068743598991162540095')
# Second solution at (1/2 + i/3, 1/3 - i/6, 1/2, 3/4, 2/3, 4/5, (5 + i)/4)
SECOND_COMPLEX_A_Z3 = ('0.51235095261207196978037517983178209', '-2.04215244149463406764329578694999548')

# heung(2, 1/3, 1/2, 3/4, 2/3, 30, 3/2 + i/16): the enclosure midpoint to 60
# significant digits. The enclosure radii are below 2e-75.
LARGE_D_VALUE = ('0.970717041493602805120284950820025474645044188837025885799404',
                 '0.0321915516851356476498338051749911643086247272700423636963543')


def second_solution(a, q, A, B, G, D, z, **kwargs):
    # DLMF 31.3.5 through heung with exponent 1 - G at the origin.
    E = 1 + A + B - G - D
    s = 1 - G
    return z**s * heung(a, q + s*(E + a*D), A + s, B + s,
                        2 - G, D, z, **kwargs)


@pytest.mark.parametrize('dps', [15, 30])
def test_reference_values(dps):
    mp.dps = dps
    third = mpf(1)/3
    a2, ac = 2, mpc(0.5, third)
    qc = mpc(third, -mpf(1)/6)
    z1, z2, z3 = 0.25, 0.25+0.25j, 1.25+0.25j
    # The Sage references were computed for these parameters.
    p = (0.5, 0.75, mpf(2)/3, mpf(4)/5)
    # Reference strings are parsed at the current precision.
    assert heung(a2, third, *p, z1).ae(mpc(*HL_REAL_A_Z1))
    assert heung(a2, third, *p, z3).ae(mpc(*HL_REAL_A_Z3))
    assert heung(ac, qc, *p, z3).ae(mpc(*HL_COMPLEX_A_Z3))
    assert second_solution(a2, third, *p, z2).ae(mpc(*SECOND_REAL_A_Z2))
    assert second_solution(a2, third, *p, z3).ae(mpc(*SECOND_REAL_A_Z3))
    assert second_solution(ac, qc, *p, z3).ae(mpc(*SECOND_COMPLEX_A_Z3))


@pytest.mark.parametrize('dps', [15, 50, 80])
def test_elementary_case(dps):
    # These parameters give 2/((1-z)*sqrt(4-z)).
    mp.dps = dps
    args = (4, 2.25, 1.5, 1.5, 0.5, 2)
    # z = 2 and z = 9 are on the cut [1, inf), before and after a = 4.
    for z in [mpf(1)/5, 1.5+0.5j, -3+2j, 6-1j, -7, 2, 9]:
        got = heung(*args, z)
        with mp.workdps(dps + 10):
            ref = 2/((1 - z)*sqrt(4 - z))
        # Relative only: ref drops to 0.075 at z = -7, where the default
        # absolute tolerance would admit an error of 128 ulps.
        assert got.ae(ref, rel_eps=8*mp.eps, abs_eps=0)


@pytest.mark.parametrize('dps', [15, 50])
def test_hypergeometric_reduction(dps):
    # E = 0 and q = a*A*B reduce Heun to 2F1 (DLMF 31.7.1).
    mp.dps = dps
    A, B, G = mpf(1)/3, mpf(5)/7, 0.75
    for a in [3, mpc(0.5, mpf(7)/10), -2]:
        for z in [mpf(1)/3, mpc(3, 14)/10, -2.5+0.25j]:
            got = heung(a, a*A*B, A, B, G, A + B + 1 - G, z)
            with mp.workdps(dps + 10):
                ref = mp.hyp2f1(A, B, G, z)
            assert got.ae(ref)


@pytest.mark.parametrize('dps', [15, 50])
def test_quadratic_reduction(dps):
    # Hl(a, q; A, B, G, D; z)
    #     = 2F1(A/2, B/2; (G + 1)/2; z**2)
    # for a = -1, q = 0, D = (A + B - G + 1)/2 and z outside
    # the cuts (-inf, -1] and [1, inf). See Eq. (3.8) in R. S. Maier,
    # J. Differential Equations 213 (2005), 171-203, arXiv:math/0203264v4.
    mp.dps = dps
    A, B, G = mpf(1)/3, mpf(5)/7, 0.75
    for z in [mpf(1)/3, mpc(3, 14)/10, mpc(2, -1)/5]:
        got = heung(-1, 0, A, B, G, (A + B + 1 - G)/2, z)
        with mp.workdps(dps + 10):
            ref = mp.hyp2f1(A/2, B/2, (G + 1)/2, z**2)
        assert got.ae(ref)


# DLMF 31.7.2 to 31.7.4 hold with the principal branch of 2F1 only while its
# argument, a polynomial in z, does not cross the cut [1, inf) along the
# segment from 0 to z. Every z tested below satisfies this.
@pytest.mark.parametrize('z', [0.25, -2, 0.5-0.25j, -1.5+0.5j])
@pytest.mark.parametrize('dps', [15, 50])
def test_dlmf_31_7_reductions(dps, z):
    mp.dps = dps
    z = mp.convert(z)
    A, B, G = mpf(1)/3, mpf(5)/7, 0.75
    # DLMF 31.7.2
    got = heung(2, A*B, A, B, G, A + B - 2*G + 1, z)
    with mp.workdps(dps + 10):
        ref = mp.hyp2f1(A/2, B/2, G, 1 - (1 - z)**2)
    assert got.ae(ref)
    # DLMF 31.7.3
    got = heung(4, A*B, A, B, 0.5, 2*(A + B)/3, z)
    with mp.workdps(dps + 10):
        ref = mp.hyp2f1(A/3, B/3, 0.5, 1 - (1 - z)**2*(1 - z/4))
    assert got.ae(ref)
    # DLMF 31.7.4
    G = (A + B + 1)/3
    got = heung(mpc(0.5, sqrt(3)/2), A*B*mpc(0.5, sqrt(3)/6), A, B, G, G, z)
    with mp.workdps(dps + 10):
        ref = mp.hyp2f1(A/3, B/3, G, 1 - (1 - mpc(1.5, -sqrt(3)/2)*z)**3)
    assert got.ae(ref)


def test_polynomial_and_trivial_solutions():
    assert heung(2, 2, -1, 2, 1, -8, -1) == 0
    z = -1 + mpf(2)**-30
    # 1 + z = 2**-30, where the default absolute tolerance 2**-49 would
    # allow a relative error of 2**-19.
    assert heung(2, 2, -1, 2, 1, -8, z).ae(1 + z, rel_eps=8*mp.eps, abs_eps=0)
    z = 3+1j
    assert heung(2, 2, -1, 2, 1, -8, z).ae(1 + z)
    for z in [0.25, 1.25+0.25j]:
        assert heung(2, 0, 0, 0.75, 2/3, 0.8, z) == 1
    # 1 - z/3 is the exact solution, with its zero z = 3 on the branch cut.
    v = heung(6, -2, -1, 7, 1, 2, 3)
    assert v == 0 and type(v) is mpc


def test_precision_retry():
    # Strong cancellation along the path: 30 guard bits give a wrong
    # value, so the working precision must adapt.
    z = 1.5+0.0625j
    got = heung(2, 1/3, 0.5, 0.75, 2/3, 30, z)
    assert got.ae(mpc(*LARGE_D_VALUE))
    with mp.workdps(40):
        # Build the inputs inside, so 1/3 and 2/3 carry 40 digits.
        hi = heung(2, mpf(1)/3, 0.5, 0.75, mpf(2)/3, 30, z)
        assert hi.ae(mpc(*LARGE_D_VALUE))
    assert got.ae(hi)


@pytest.mark.parametrize('dps', [15, 30])
def test_small_value_near_polynomial_root(dps):
    # 1 + z is the exact solution; just off the root z = -1 the value is
    # small but nonzero, and must not be mistaken for rounding noise.
    mp.dps = dps
    z = mp.fadd(-1, mpf(2)**-(mp.prec + 40), exact=True)
    got = heung(2, 2, -1, 2, 1, -8, z)
    assert got != 0
    # got is about 2**-(prec + 40), so only a relative check is meaningful.
    assert got.ae(1 + z, rel_eps=8*mp.eps, abs_eps=0)


def test_exact_zero_near_singular_point_may_not_converge():
    # H = 1 - z/z0 is an exact solution with H(z0) = 0, but the path passes
    # close to z = 1, where rounding errors grow faster than the noise
    # estimate, so heung raises instead of returning 0.
    z0 = 1+0.125j
    with pytest.raises(mp.NoConvergence):
        heung(2*z0, -2, -1, 42-160j, 1, 20, z0, maxprec=700)


def test_step_below_working_precision_retries():
    # z is closer to the singular point 1 than the first working precision
    # resolves, so a step cannot advance and the precision must increase.
    for s in [-1, 1]:  # z = 1 + 2**-88 is on the branch cut
        with mp.workprec(200):
            z = 1 + s*mpf(2)**-88
        v = heung(4, 2.25, 1.5, 1.5, 0.5, 2, z)
        with mp.workprec(300):
            ref = 2/((1 - z)*sqrt(4 - z))
        assert v.ae(ref)


# Inputs (a, q, A, B, G, D, z) for the identity tests. Both
# sides of an identity get the same input, so plain floats serve at every
# precision, unlike the integer ratios of the value checks. P_* are (q,
# A, B, G, D).
P_REAL = (1/3, 0.5, 0.75, 2/3, 0.8)
P_COMPLEX_Q = (1/3 - 1j/6, 0.5, 0.75, 2/3, 0.8)
P_NEGATIVE_G = (-1.25, 7/3, -0.2, -1.5, 2.5)
P_COMPLEX = (1 + 2j, 0.5 + 1j, -1/3 + 0.5j, 1.25 - 1j, 1.5 + 1j/3)

# Every case has Im(a)*Im(z) <= 0, which is enough for both sides of
# test_mobius_identity to reach the same branch.
IDENTITY_CASES = [
    (2, *P_REAL, 0.1),                            # Maclaurin series only
    (2, *P_REAL, -0.75),                          # real, inside the unit disk
    (2, *P_COMPLEX_Q, 1.25 + 0.25j),              # past 1, short of a
    (-1.5, *P_NEGATIVE_G, -2 + 0.5j),         # near the cut through a < 0
    (1/3, *P_COMPLEX_Q, 0.25 + 0.25j),            # 0 < a < 1 and |z| > a
    (0.75, *P_COMPLEX, -5),                       # complex exponents, far z
    (0.5 + 1j/3, *P_REAL, 2 - 3j),                # complex a, far z
    (1 + 0.25j, *P_NEGATIVE_G, 0.75 - 0.5j),  # a close to 1
    (3 - 2j, *P_COMPLEX, 1.25 + 0.125j),          # near the cut [1, inf)
    (0.75, 1/3, 0.5, 0.75, -20.5, 30, -50),       # large, precision retry
    (2, 25, 20.5, -22.25, 2/3, 0.8, -50),         # large, value near 1e32
]


@pytest.mark.parametrize('args', IDENTITY_CASES + [
    # Complex a with z in the same open half-plane, so not in IDENTITY_CASES.
    # On the first input the two sides of test_mobius_identity lie on
    # different branches.
    (0.5 + 1j/3, *P_COMPLEX_Q, 1.25 + 0.25j),     # path passes between 1 and a
    (0.5 + 1j/3, *P_REAL, 0.75 + 0.625j),         # near the cut through a
])
def test_symmetries(args):
    a, q, A, B, G, D, z = args
    v = heung(a, q, A, B, G, D, z)
    assert heung(a, q, B, A, G, D, z).ae(v)
    c = [mp.conj(x) for x in (a, q, A, B, G, D, z)]
    assert heung(*c).ae(v.conjugate())


@pytest.mark.parametrize('dps', [15, 30])
@pytest.mark.parametrize('args', IDENTITY_CASES)
def test_mobius_identity(args, dps):
    # DLMF 31.3.13, from the map z -> z/(z-1). The map bends the segment from
    # 0 to z into a circular arc, while heung follows the chord. Arc and
    # chord stay on the side of the real axis where z/(z-1) lies. When
    # Im(a)*Im(z) <= 0 the singular point a/(a-1) is not on that side, so
    # both paths reach the same branch.
    mp.dps = dps
    a, q, A, B, G, D, z = [mp.convert(x) for x in args]
    v = heung(a, q, A, B, G, D, z)
    with mp.workdps(dps + 10):
        ref = (1 - z)**(-A)*heung(a/(a - 1), (a*A*G - q)/(a - 1),
                                  A, A + 1 - D, G,
                                  A + 1 - B, z/(z - 1))
    assert v.ae(ref)


@pytest.mark.parametrize('args', [
    (0, 1, 1, 1, 1, 1, 0.5),                  # a = 0
    (1, 1, 1, 1, 1, 1, 0.5),                  # a = 1
    (0, 2, 0, 1, 1, 1, 0),                    # a = 0 before the z = 0 shortcut
    (2, 1, 1, 1, 0, 1, 0.5),                  # G = 0
    (2, 1, 1, 1, -1, 1, 0.5),
    (2, 1, 1, 1, -2, 1, 0.5),
    (2, 0, 0, 1, -2, 1, 0.5),                 # pole cancels (H = 1), still rejected
    (2, 1, 1, 1, 1, 1, 1),                    # z = 1
    (2, 1, 1, 1, 1, 1, 2),                    # z = a
    (-2, 1, 1, 1, 1, 1, -2),
    (0.5 + 1j/3, 1, 1, 1, 1, 1, 0.5 + 1j/3),
    (2, 1, 1, 1, 1, 1, inf),
    (2, nan, 1, 1, 1, 1, 0.5),
    (2, 1, 1, 1, 1, inf, 0.5),
])
@pytest.mark.parametrize('ctx', [mp, fp])
def test_domain_errors(ctx, args):
    with pytest.raises(ValueError):
        ctx.heung(*args)


@pytest.mark.parametrize('dps', [15, 50])
@pytest.mark.parametrize('a', [3, -2, 2 - 1j, 2 + 1j])
def test_branch_cuts_hypergeometric(a, dps):
    # On [1, inf), hyp2f1 returns the limit from Im(z) < 0.
    mp.dps = dps
    A, B, G = mpf(1)/3, mpf(5)/7, 0.75
    for t in [1.5, 5]:
        ref = mp.hyp2f1(A, B, G, t)
        # z = t on the cut [1, inf), with E = 0 and q = a*A*B (DLMF 31.7.1)
        assert heung(a, a*A*B, A, B, G, A + B + 1 - G, t).ae(ref)
        # z = t*a on the cut {t*a}: for D = 0 and q = A*B, the local Heun
        # function is 2F1(A, B; G; z/a).
        assert heung(a, A*B, A, B, G, 0, t*a).ae(ref)


@pytest.mark.parametrize('a, z', [
    (2, 1.5),                 # on [1, inf), short of a
    (0.5, 1.5),               # on both cuts
    (0.5, 0.75),              # on the cut from a, short of 1
    (-2, 1.5),
    (-2, -3),
    (1j, 2j),
    (2 - 1j, 3),              # [1, inf) and {t*a}, where the path
    (2 + 1j, 3 + 1.5j),       # passes between 1 and a
])
def test_branch_cuts_limit(a, z):
    # The value on a cut is the limit of Hl(z*exp(-i*s)) for s -> 0+.
    v = heung(a, *P_REAL, z)
    assert type(v) is mpc
    # Only the value from the side of the limit is close to v.
    h = 1j/64
    assert mp.almosteq(heung(a, *P_REAL, z*(1 - h)), v, 0.1)
    assert not mp.almosteq(heung(a, *P_REAL, z*(1 + h)), v, 0.1)
    fv = fp.heung(a, *P_REAL, z)
    assert type(fv) is complex
    assert fp.almosteq(fv, complex(v), 1e-12)


def test_near_pole_G_accepted():
    v = heung(2, 1, 0.5, 1/3, -2 + mpf(2)**-40, 1, 0.25)
    assert mp.isfinite(v)


def test_zero_argument():
    assert heung(2, 1, 1, 1, 1, 1, 0) == 1
    assert heung(2, 1, 1, 1, 1, 1, mpc(0)) == 1


def test_context_and_types():
    prec = mp.prec
    args = (2, 1/3, 0.5, 0.75, 2/3, 0.8)
    r = heung(*args, 0.25)
    assert mp.prec == prec
    assert type(r) is mpf
    c = heung(*args, 0.25+0.25j)
    assert type(c) is mpc
    with pytest.raises(ValueError):
        heung(2, 1, 1, 1, 1, 1, 1)
    assert mp.prec == prec
    with pytest.raises(mp.NoConvergence):
        heung(*args, 0.25, maxprec=60)
    assert mp.prec == prec

    ctx = mp.clone()
    ctx.prec = 100
    v = ctx.heung(*args, 0.25)
    assert mp.prec == prec
    assert ctx.prec == 100
    with mp.workdps(40):
        ref = heung(*args, 0.25)
    # v.ae uses the tolerance of ctx, 2**-96.
    assert v.ae(ref)
    # v is rounded to 100 bits, so it differs from the 136-bit reference.
    assert abs(v - ref) > 0

    fargs = (2, 1/3, 1/2, 3/4, 2/3, 4/5)
    assert type(fp.heung(*fargs, 1/4)) is float
    assert type(fp.heung(*fargs, (1 + 1j)/4)) is complex
    assert type(fp.heung(*fargs, 1/4 + 0j)) is complex
    r = fp.heung(*fargs, 0)
    assert r == 1 and type(r) is float
    c = fp.heung(*fargs, 0j)
    assert c == 1 and type(c) is complex
    assert mp.prec == prec


def test_maxterms_limit():
    with pytest.raises(mp.NoConvergence):
        heung(2, 1/3, 0.5, 0.75, 2/3, 0.8, 0.25, maxterms=3)
    assert mp.prec == 53
    # For these arguments the power series at 0 stays below 40 terms, but the
    # Taylor series about later points on the path to z need more.
    with pytest.raises(mp.NoConvergence):
        heung(-4, 0.375, 0.5, 0.75, 1.25, 0, -3, maxterms=40)
    assert mp.prec == 53


def test_mpc_input_with_zero_imaginary_part_returns_mpc():
    args = (2, 1/3, 0.5, 0.75, 2/3, 0.8)
    for z in [mpc(0.25, 0), mpc(0)]:
        assert type(heung(*args, z)) is mpc
    assert heung(*args, mpc(0.25, 0)).ae(heung(*args, 0.25))


@pytest.mark.parametrize('args', [
    (2, 1/3, 1/2, 3/4, 2/3, 4/5, 1/4),
    (2, 1/3, 1/2, 3/4, 2/3, 4/5, (5 + 1j)/4),
    (0.5 + 1j/3, 1/3 - 1j/6, 1/2, 3/4, 2/3, 4/5, (5 + 1j)/4),
    (4, 9/4, 3/2, 3/2, 1/2, 2, 0.2),
    (4, 9/4, 3/2, 3/2, 1/2, 2, 1.5 + 0.5j),
    (4, 9/4, 3/2, 3/2, 1/2, 2, -3 + 2j),
    (4, 9/4, 3/2, 3/2, 1/2, 2, 6 - 1j),
    (4, 9/4, 3/2, 3/2, 1/2, 2, -7.0),
])
def test_fp_values(args):
    got = fp.heung(*args)
    # mp.convert of a double is exact, so mp evaluates the same input.
    with mp.workdps(30):
        ref = complex(mp.heung(*args))
    assert abs(got - ref) <= 1e-12*abs(ref)


def test_fp_cut_test_is_exact():
    # In doubles, z*conj(a) for z one ulp below a = 0.21 rounds onto the cut.
    args = (0.21, 1, 0.5, 0.75, 2/3, 0.8)
    with pytest.raises(ValueError):
        fp.heung(*args, 0.21)
    z = 0.21 - 2**-55
    with mp.workdps(30):
        ref = float(mp.heung(*args, z))
    assert abs(fp.heung(*args, z) - ref) <= 1e-12*abs(ref)


def test_fp_step_not_resolved():
    # Near the singular point z = 1, each Taylor step moves the center of the
    # expansion by a third of its distance to 1. The real part of the center
    # stops at 1 - 2**-53, the largest double below 1, because adding 2**-53/3
    # to 1 - 2**-53 rounds back to 1 - 2**-53.
    for z in [1+1e-20j, 1 + 2**-51]:  # the second z is on the branch cut
        with pytest.raises(fp.NoConvergence, match='cannot be resolved'):
            fp.heung(2, 1/3, 0.5, 0.75, 2/3, 0.8, z)
