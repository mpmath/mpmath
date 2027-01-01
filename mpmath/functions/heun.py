from .functions import defun, defun_static


def _min_terms(a, q, alpha, beta, gamma, delta, epsilon):
    # Terms can grow for about as many indices as the parameters are large,
    # so a series may not stop on small terms before this index.
    size = (abs(q) + abs(a*delta) + abs(epsilon) + abs(gamma) + abs(alpha) +
            abs(beta))
    return int(size) + 2


def _origin_terms(ctx, z, a, q, alpha, beta, gamma, epsilon, delta, maxterms):
    # Generates the terms bt_n = b_n z^n, n = 1, 2, ..., maxterms, of the power
    # series of the local Heun function Hl at 0. Motygin (arXiv:1506.03848,
    # section 3; DLMF 31.3.3 with n = j + 1) gives the recurrence, with
    #   bt_{-1} = 0 and bt_0 = 1,
    #   P_n bt_n = z Q_n bt_{n-1} + z^2 R_n bt_{n-2}.
    # Raises NoConvergence instead of producing the term with index
    # maxterms + 1.
    eps_ad = epsilon + a*delta
    a1 = a + 1
    z2 = z*z
    prev1 = ctx.one   # bt_{n-1}
    prev2 = ctx.zero  # bt_{n-2}
    for n in range(1, maxterms + 1):
        P = a*n*(gamma - 1 + n)
        Q = q + (n-1)*(a1*(gamma + n - 2) + eps_ad)
        R = -(n - 2 + alpha)*(n - 2 + beta)
        bt = (z*Q*prev1 + z2*R*prev2) / P
        yield bt
        prev2 = prev1
        prev1 = bt
    raise ctx.NoConvergence(f"heung: more than maxterms={maxterms} "
                            "terms needed in one series")


def _ordinary_terms(ctx, z0, h, ct0, ct1, a, q, alpha, beta, gamma,
                    delta, epsilon, maxterms):
    # Generates the terms ct_n = c_n h^n, n = 2, 3, ..., maxterms, of the
    # Taylor series about z_0 of a solution H of the Heun equation (in
    # heung, the continuation of Hl), where h = z - z_0, ct0 = H(z_0) and
    # ct1 = h H'(z_0). Motygin (arXiv:1506.03848, section 4) gives the
    # recurrence, with
    #   ct_{-1} = 0,
    #   P_n ct_n = h Q_n ct_{n-1} + h^2 R_n ct_{n-2} + h^3 S_n ct_{n-3}.
    # Raises NoConvergence instead of producing the term with index
    # maxterms + 1.
    gde = gamma + delta + epsilon
    eps_ad = epsilon + a*delta
    a1 = a + 1
    ab = alpha*beta
    z0sq = z0*z0
    p0 = z0*(z0 - 1)*(z0 - a)
    h2 = h*h
    h3 = h2*h
    prev1 = ct1  # ct_{n-1}
    prev2 = ct0  # ct_{n-2}
    prev3 = ctx.zero  # ct_{n-3}
    for n in range(2, maxterms + 1):
        P = -n*(n-1)*p0
        Q = (n-1)*((gde + 3*(n-2))*z0sq + (a1*(4 - 2*n - gamma) - eps_ad)*z0
                   + a*(gamma + n - 2))
        R = (((n-2)*(2*gde + 3*(n-3)) + ab)*z0 - q
             - (n-2)*(a1*(gamma + n - 3) + eps_ad))
        S = (n-3)*(gde + n - 4) + ab
        ct = (h*Q*prev1 + h2*R*prev2 + h3*S*prev3) / P
        yield ct
        prev3 = prev2
        prev2 = prev1
        prev1 = ct
    raise ctx.NoConvergence(f"heung: more than maxterms={maxterms} "
                            "terms needed in one series")


def _series(ctx, terms, n, S0, S1, eps, run, nmin):
    # Adds the terms t_{n+1}, t_{n+2}, ... to the partial sums S0 = sum t_m
    # and S1 = sum m*t_m, which start with the terms m <= n. Stops after
    # `run` consecutive terms that are exactly zero (all later terms are then
    # zero too), or, once n >= nmin, after `run` consecutive terms with
    # m*|t_m| <= eps*max(|S0|, |S1|). The caller sets `run` above the number
    # of earlier terms the recurrence uses (2 for the power series at 0, 3
    # for the Taylor series about z_0), so `run` consecutive zero terms mean
    # that all later terms are zero. The generator `terms` raises
    # NoConvergence when the sum needs more terms than maxterms allows.
    small = zeros = 0
    for t in terms:
        n += 1
        S0 += t
        S1 += n*t
        zeros = zeros + 1 if not t else 0
        if zeros >= run:
            break
        if n*abs(t) <= eps*max(abs(S0), abs(S1)):
            small += 1
            if small >= run and n >= nmin:
                break
        else:
            small = 0
    return S0, S1


def _next_center(ctx, w, z, lim):
    # Returns (center, h) for the step from w toward z, at most lim long. The
    # exact differences keep w + h equal to the next center, so the series is
    # summed at the point the next step starts from.
    rem = ctx.fsub(z, w, exact=True)
    rr = abs(rem)
    if rr <= lim:
        return z, rem
    wn = w + rem*(lim/rr)
    return wn, ctx.fsub(wn, w, exact=True)


def _on_ray(ctx, z, b):
    # True when z = t*b for a real t >= 1, tested exactly (no rounding).
    # That holds exactly when z*conj(b) = pr + i*pim has pim == 0 and
    # pr >= |b|**2.
    # .real and .imag return the parts unrounded, unlike ctx.re and ctx.im.
    zr, zi, br, bi = z.real, z.imag, b.real, b.imag
    pr = ctx.fadd(ctx.fmul(zr, br, exact=True), ctx.fmul(zi, bi, exact=True),
                  exact=True)
    pim = ctx.fsub(ctx.fmul(zi, br, exact=True), ctx.fmul(zr, bi, exact=True),
                  exact=True)
    b2 = ctx.fadd(ctx.fmul(br, br, exact=True), ctx.fmul(bi, bi, exact=True),
                  exact=True)
    return pim == 0 and pr >= b2


@defun
def _heun_evaluate(ctx, a, q, alpha, beta, gamma, delta, path, maxterms):
    # Evaluates Hl(z) at the last point z of path, by continuation from 0
    # along straight segments through the points of path, at the current
    # ctx.prec (wp). Returns (Hl(z), scale), where scale is the largest |Hl|
    # or |h*Hl'| of any series sum on the path. 2**-wp * scale estimates the
    # absolute rounding noise, without the growth of errors along the path.
    # Returns None when a step can no longer be resolved at this precision.
    # Raises NoConvergence when a series needs more than maxterms terms.
    wp = ctx.prec
    eps = ctx.ldexp(ctx.one, -wp)
    epsilon = 1 + alpha + beta - gamma - delta
    nmin = _min_terms(a, q, alpha, beta, gamma, delta, epsilon)

    # First step: Maclaurin series.
    w, h = _next_center(ctx, ctx.zero, path[0], min(ctx.one, abs(a))/3)
    terms = _origin_terms(ctx, h, a, q, alpha, beta, gamma, epsilon, delta,
                          maxterms)
    S0, S1 = _series(ctx, terms, 0, ctx.one, ctx.zero, eps, 3, nmin)
    scale = max(abs(S0), abs(S1))
    H = S0
    Hp = S1/h

    # Later steps: Taylor series about the current center.
    for z in path:
        while w != z:
            d = min(abs(w), abs(w-1), abs(w-a))
            wn, h = _next_center(ctx, w, z, d/3)
            # Close to a singular point, rounding wn can remove most of the
            # step, and the loop would not reach z.
            if wn != z and abs(h) < d/6:
                return None
            t1 = Hp*h
            terms = _ordinary_terms(ctx, w, h, H, t1, a, q, alpha, beta, gamma,
                                    delta, epsilon, maxterms)
            S0, S1 = _series(ctx, terms, 1, H + t1, t1, eps, 4, nmin)
            scale = max(scale, abs(S0), abs(S1))
            w = wn
            H = S0
            Hp = S1/h
    return H, scale


@defun
def _heun_path(ctx, z, a):
    # Returns the points that _heun_evaluate joins by straight segments,
    # starting from 0. For z on a cut, the first segment is at the angle
    # atan(tau) clockwise from z, to pass the singular point where the cut
    # starts. The other singular point b is at the clockwise angle phi from z.
    # If phi > 0, the bound atan(tau) <= phi/2 keeps b outside the triangle
    # between the path and the segment from 0 to z.
    if _on_ray(ctx, z, ctx.one):
        b = a
    elif _on_ray(ctx, z, a):
        b = ctx.one
    else:
        return (z,)
    phi = ctx.arg(z/b)
    tau = ctx.tan(min(phi, ctx.pi/2)/2) if phi > 0 else 1
    return z*ctx.mpc(1, -tau)/2, z


# @defun would overwrite FPContext._heunsum when a context is created.
@defun_static
def _heunsum(ctx, a, q, alpha, beta, gamma, delta, z, maxterms, maxprec):
    path = ctx._heun_path(z, a)
    prec = ctx.prec
    g = 30
    checkbits = 20
    # Rounding errors add up over the steps of a path, so the noise estimate
    # 2**-wp2 * s2, with s2 the scale returned by _heun_evaluate, is widened
    # by this many bits. The estimate still does not include error growth
    # along the path.
    noisebits = 12
    while True:
        wp1 = prec + g
        wp2 = wp1 + checkbits
        if wp2 > maxprec:
            raise ctx.NoConvergence("heung: working precision above "
                                    f"maxprec={maxprec} needed")
        with ctx.workprec(wp1):
            r1 = ctx._heun_evaluate(a, q, alpha, beta, gamma, delta, path,
                                    maxterms)
        r2 = None
        if r1 is not None:
            with ctx.workprec(wp2):
                r2 = ctx._heun_evaluate(a, q, alpha, beta, gamma, delta,
                                        path, maxterms)
        if r2 is not None:
            (v1, _), (v2, s2) = r1, r2
            # Both values come from the same path at different
            # precisions, so agreement means the guard bits sufficed.
            if ctx.almosteq(v1, v2, rel_eps=ctx.ldexp(ctx.one, -(prec+2)),
                            abs_eps=0):
                break
            # At a zero of Hl only rounding noise remains, and two noisy
            # values rarely agree. Return 0 only when v2 is within the
            # noise estimate and the estimate is below 2**-(2*prec + 40),
            # far below the scale H(0) = 1. A higher estimate cannot tell
            # a zero from too few guard bits or from a small true value,
            # so the guard bits keep doubling. The estimate misses error
            # growth along the path, so for an exact zero reached near a
            # singular point it may never get small enough, and the loop
            # ends in NoConvergence.
            noise = s2*ctx.ldexp(ctx.one, noisebits - wp2)
            if abs(v2) <= noise <= ctx.ldexp(ctx.one, -(2*prec + 40)):
                v2 = ctx.mpc(0) if isinstance(v2, ctx.mpc) else ctx.zero
                break
        g *= 2
    return +v2


@defun
def heung(ctx, a, q, alpha, beta, gamma, delta, z, *, maxprec=None,
          maxterms=None):
    r"""
    Evaluates the general Heun function `H_\ell(a, q; \alpha, \beta, \gamma,
    \delta; z)` (DLMF 31.3.1), the solution of the Heun equation

    .. math ::

        \frac{d^2 H}{dz^2} + \left(\frac{\gamma}{z} + \frac{\delta}{z-1} +
        \frac{\epsilon}{z-a}\right) \frac{dH}{dz} +
        \frac{\alpha\beta z - q}{z(z-1)(z-a)} H = 0,
        \qquad \epsilon = \alpha + \beta + 1 - \gamma - \delta,

    that is analytic at `z = 0` and normalized by `H(0) = 1`. The parameters
    are `a` (the finite singular point other than 0 and 1, `a \ne 0, 1`), the
    accessory parameter `q`, and the exponent parameters `\alpha`, `\beta`,
    `\gamma`, `\delta`. The function is continued analytically from the
    origin to `z` along the straight segment, in the plane cut along the two
    rays
    `\{t : t \in \mathbb{R}, t \ge 1\}` and
    `\{t a : t \in \mathbb{R}, t \ge 1\}`. For `z` on one of these branch
    cuts, the value is the limit of `H_\ell(a, q; \alpha, \beta, \gamma,
    \delta; z e^{-is})` for `s \to 0^+`, and it is returned as a complex
    number also for real arguments. On `[1, \infty)` this is the limit from
    `\operatorname{Im} z < 0`, as for :func:`~mpmath.hyp2f1`.

    A ``ValueError`` is raised if `a` is 0 or 1, if `\gamma` is a nonpositive
    integer (the solution at the origin is then not defined by this
    normalization), if any parameter is infinite or NaN, if `z` is NaN, or if
    `z` is one of the singular points `1` and `a`. ``NotImplementedError`` is
    raised if `z` is infinite. Evaluation can be slow for `z` very close to a
    branch cut.

    The keyword arguments *maxprec* (largest working precision in bits) and
    *maxterms* (largest term index in one series) limit the work, and
    ``NoConvergence`` is raised when either is exceeded. *maxprec* bounds the
    precision that the automatic increase (see the Algorithm section) may
    reach, and *maxterms* bounds the length of each series.

    **Examples**

    A value inside the disk of convergence of the power series::

        >>> from mpmath import *
        >>> mp.dps = 25; mp.pretty = True
        >>> heung(2, 1/mpf(3), 0.5, 0.75, 2/mpf(3), 4/mpf(5), 0.25)
        1.071417042933064090803712

    The same value in double precision::

        >>> fp.heung(2, 1/3, 0.5, 0.75, 2/3, 0.8, 0.25)
        1.07141704293306...

    A value outside that disk, at a complex argument::

        >>> heung(2, 1/mpf(3), 0.5, 0.75, 2/mpf(3), 4/mpf(5), 1.25+0.25j)
        (1.382209817660756516579802 + 0.5411476473179165717001981j)

    With `a = 4`, `q = 9/4`, `\alpha = \beta = 3/2`, `\gamma = 1/2`,
    `\delta = 2` the function is elementary,
    `2 / ((1-z) \sqrt{4-z})`::

        >>> z = mpf(1)/5
        >>> heung(4, 2.25, 1.5, 1.5, 0.5, 2, z)
        1.282472940106442619320844
        >>> 2/((1-z)*sqrt(4-z))
        1.282472940106442619320844

    If `q = a \alpha \beta` and `\delta = \alpha + \beta + 1 - \gamma`, then
    `\epsilon = 0` and the function reduces to the Gauss hypergeometric
    function, `H_\ell = {}_2F_1(\alpha, \beta; \gamma; z)` (DLMF 31.7.1)::

        >>> mp.dps = 15
        >>> a = 3; A = 1/3; B = 5/7; G = 0.75
        >>> heung(a, a*A*B, A, B, G, A+B+1-G, 0.3)
        1.11963268820494
        >>> hyp2f1(A, B, G, 0.3)
        1.11963268820494

    The same functions on the branch cut `[1, \infty)`::

        >>> heung(a, a*A*B, A, B, G, A+B+1-G, 1.5)
        (0.697911412117495 - 1.06005763003095j)
        >>> hyp2f1(A, B, G, 1.5)
        (0.697911412117495 - 1.06005763003095j)

    The second solution at the origin, `z^{1-\gamma} H_\ell(a, q +
    (1-\gamma)(\epsilon + a\delta); \alpha+1-\gamma, \beta+1-\gamma, 2-\gamma,
    \delta; z)` (DLMF 31.3.5), is also available through ``heung``::

        >>> a, q = 2, 1/3
        >>> alpha, beta, gamma, delta = 0.5, 0.75, 2/3, 0.8
        >>> epsilon = 1 + alpha + beta - gamma - delta
        >>> s = 1 - gamma
        >>> z = 0.25+0.25j
        >>> z**s * heung(a, q + s*(epsilon + a*delta), alpha + s, beta + s,
        ...              2 - gamma, delta, z)
        (0.724567559984042 + 0.297155917497087j)

    **Algorithm**

    The power series at the origin is used for `|z| \le \min(1, |a|)/3`.
    Farther out, the solution is continued with Taylor series about points on
    the segment from 0 to `z`, each step at most one third of the distance to
    the nearest singular point. For `z` on a branch cut, this segment contains
    a singular point and is replaced by two segments that pass that point on
    the side from which the limit is taken. Cancellation in these sums can
    lose many bits, for large parameters or for a path that passes close to a
    singular point. In the ``mp`` context the working precision is therefore
    increased automatically until two evaluations at different precisions
    agree, or until the value is within an estimate of the rounding noise and
    that estimate is below `2^{-(2p+40)}`, where `p` is the precision in bits.

    Hence a true value whose absolute size is below about `2^{-(2p+40)}` may
    be returned as exactly zero, because it cannot be told apart from
    rounding noise. This can happen for example near a root of a polynomial
    solution. Larger values are not returned as zero. The noise estimate does
    not include the growth of rounding errors along the path, so an exact
    zero is returned as 0 only when the estimate is small enough. An exact
    zero reached along a path that passes close to a singular point can raise
    ``NoConvergence`` instead.

    The ``fp`` context works with ordinary 53-bit floats and cannot increase
    the precision. The accuracy check is not made, small values are not
    replaced by zero, and *maxprec* has no effect, so the result can be
    inaccurate without an error, for example for large parameters or when the
    segment from 0 to `z` passes close to a singular point. Extreme inputs can
    also raise ``OverflowError`` or ``ZeroDivisionError``, or return ``inf``
    or ``nan``.

    **References**

    1. [DLMF]_ chapter 31, Heun functions.

    2. O. V. Motygin, "On evaluation of the Heun functions",
       arXiv:1506.03848 (2015).

    3. Wolfram `HeunG <https://reference.wolfram.com/language/ref/HeunG.html>`_.
    """
    args = [ctx.convert(x) for x in (a, q, alpha, beta, gamma, delta, z)]
    a, q, alpha, beta, gamma, delta, z = args
    if ctx.isinf(z):
        raise NotImplementedError("heung: infinite z is not supported")
    if not all(ctx.isfinite(x) for x in args):
        raise ValueError("heung: arguments must be finite")
    if a == 0 or a == 1:
        raise ValueError("heung: a must differ from 0 and 1")
    if ctx.isnpint(gamma):
        raise ValueError("heung: gamma must not be a nonpositive integer")
    if z == 1 or z == a:
        raise ValueError("heung: z must differ from 1 and a")

    # Off the cuts, computation stays real when every argument is real. The
    # result type is mpc whenever any argument is an mpc, even with zero
    # imaginary part, and whenever z is on a cut.
    cplx = any(isinstance(x, ctx.mpc) for x in args)
    if not cplx or all(x.imag == 0 for x in args):
        a, q, alpha, beta, gamma, delta, z = [x.real for x in args]
    if not z:
        return ctx.mpc(1) if cplx else ctx.one

    if maxprec is None:
        maxprec = ctx._default_hyper_maxprec(ctx.prec)
    if maxterms is None:
        maxterms = 2*maxprec + 1000
    v = ctx._heunsum(a, q, alpha, beta, gamma, delta, z, maxterms=maxterms,
                     maxprec=maxprec)
    return ctx.mpc(v) if cplx else v
