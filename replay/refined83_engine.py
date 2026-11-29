"""Interval signs of the two completed real functions for D=-23 and -83."""

from math import ceil, comb, factorial, isqrt

from flint import acb, acb_poly, arb, ctx, dirichlet_char


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def theta_coefficients(disc, limit):
    """Half the difference of the principal and nonprincipal theta series."""
    def theta(a):
        counts = [0] * (limit + 1)
        bound = isqrt(4*a*limit // disc)
        for y in range(-bound, bound+1):
            xmax = isqrt(4*a*limit - disc*y*y)
            for x in range(-xmax + (y+xmax) % (2*a), xmax+1, 2*a):
                counts[(x*x + disc*y*y) // (4*a)] += 1
        return counts

    require(disc in (23, 83), "unsupported discriminant")
    first, second = theta(1), theta(2 if disc == 23 else 3)
    require(all((x-y) % 2 == 0 for x,y in zip(first, second)), "theta parity")
    return [(x-y)//2 for x,y in zip(first, second)]


def direct_endpoints(disc, family, scale, tick):
    """Evaluate one interval directly; this route is intended for low heights."""
    require(disc in (23,83) and family in ("chi","f") and 1 < tick, "invalid input")
    height = (tick + scale) // scale
    ctx.prec = scale.bit_length() + 256 + 3*height
    h = [(arb(tick+direction)/scale) for direction in (-1,1)]
    if family == "chi":
        character = dirichlet_char(disc, disc-1)
        for n in range(disc):
            value = 0 if n == 0 else (1 if pow(n, (disc-1)//2, disc) == 1 else -1)
            require(character(n) == value, "quadratic character")
        values = []
        for t in h:
            s = acb(arb(1)/2, t)
            u = (s+1)/2
            value = acb(disc/arb.pi())**u * u.gamma() * s.dirichlet_l(character)
            require(value.imag.contains(0), "nonreal completion")
            values.append(value.real)
        return tuple(values)

    b = 2*arb.pi()/arb(disc).sqrt()
    limit = ceil(float(ctx.prec * arb(2).log()/b)) + 2
    # On Re(s)=1/2, |integral_1^infty e^(-bny)y^(s-1)dy| <= e^(-bn)/(bn).
    # The normalized class-character coefficients satisfy |a_n| <= d(n) <= n.
    tail = 2*(-b*(limit+1)).exp() / (b*(1-(-b).exp()))
    coeffs = theta_coefficients(disc, limit)
    results = []
    for t in h:
        s = acb(arb(1)/2, t)
        value = arb(0)
        for n, c in enumerate(coeffs):
            if c:
                z = acb(b*n)
                value += 2*c*(z.gamma_upper(s) / (z**s)).real
        results.append(value + arb(0, tail.upper()))
    return tuple(results)


def fft_endpoints(disc, family, scale, ticks, *, height=5000, precision=3000,
                  H=8500, WID=14, BASE=2**18, FULL=2**21, W=1080, L=1940,
                  STRIP=23, deficit=20):
    """Yield two outward Arb enclosures per radius-one tick; consume in order."""
    require(disc in (23,83) and family in ("f","chi"), "unsupported series")
    require(2*H*WID < BASE and FULL % BASE == 0 and W>0 and W%2==0, "FFT layout")
    require(all(1<t<height*scale-1 for t in ticks), "endpoint outside range")
    ctx.prec = precision
    half = arb(1)/2
    a, k = (half, 1) if family=="f" else (arb(3)/4, half)
    b = 2*arb.pi()/arb(disc).sqrt() if family=="f" else arb.pi()/disc
    phi = arb.pi()/2 - arb(1)/deficit
    unit = acb(0,phi).exp()
    beta = b*(phi+arb(1)/STRIP).cos()
    require(0 < phi and phi+arb(1)/STRIP < arb.pi()/2 and beta>0, "contour strip")
    require(2/(beta*(beta.exp()-1)) < 10**8, "strip integral")
    w0 = b*unit.real
    cutoff = ceil(L/float(w0)) + 2
    edge = w0 * arb(WID).exp()
    require(edge>1, "omitted theta tail must decrease")
    discard = (cutoff+2)*arb(-L).exp() / (1-(-w0).exp())**2
    truncation = (2*(WID+1)*(a*WID).exp()*discard
                  + 2*(-edge).exp()/(w0*(1-(-edge).exp())**2))
    if family=="f":
        degree = 1 << cutoff.bit_length()
        cs = theta_coefficients(disc, degree)
        powers = {1<<j:acb_poly(cs[:(1<<j)+1]) for j in range(degree.bit_length())}
    else:
        chi = [0 if n%disc==0 else (n if pow(n,(disc-1)//2,disc)==1 else -n)
               for n in range(isqrt(cutoff)+2)]
    step, astep = (arb(1)/H).exp(), (a/H).exp()
    eu, ea = arb(1), arb(1)
    prefactor = acb(0,a*phi).exp()/H
    vals = []
    for _ in range(H*WID+1):
        wt = b*unit*eu
        n = ceil(L/float(wt.real)) + 1
        require(n <= cutoff and wt.real*n > L, "theta truncation")
        z = (-wt).exp()
        if family=="f":
            value = powers[1 << (n-1).bit_length()](z)
        else:
            value = acb(0)
            power, ratio, z2 = z, z**3, z*z
            for m in range(1, isqrt(n)+1):
                if chi[m]:
                    value += chi[m]*power
                power *= ratio
                ratio *= z2
        vals.append(prefactor*ea*value)
        eu *= step
        ea *= astep
    require(abs(vals[0]) + 2*sum(abs(v) for v in vals[1:]) < 10**6, "derivative bound")
    print(f"D=-{disc} {family}: Fourier weights ready", flush=True)

    dt = 2*arb.pi()*H/FULL/k
    first = -W
    last = ceil(height/float(dt))+W
    samples = [None]*(last-first+1)
    pieces = FULL//BASE
    for off in range(pieces):
        arr = [acb(0)]*BASE
        arr[0] = vals[0].real
        rot, phase = acb(0,2*arb.pi()*off/FULL).exp(), acb(1)
        for j in range(1,len(vals)):
            phase *= rot
            v = vals[j]*phase
            arr[j], arr[BASE-j] = v.conjugate(), v
        transform = acb.dft(arr)
        del arr
        for pos in range(first+(off-first)%pieces,last+1,pieces):
            samples[pos-first] = transform[((pos-off)//pieces)%BASE].real
        del transform
    del vals
    interpolation = arb(10)**6*(WID*k*dt)**W * factorial(W//2)**2/factorial(W)
    alias = 2*arb(10)**8 * (-(2*arb.pi()*H-k*height)/STRIP).exp() / (1-(-2*arb.pi()*H/STRIP).exp())
    error = arb(0, (truncation+interpolation+alias).upper())
    print(f"D=-{disc} {family}: uniform error {error.rad().str(8)}", flush=True)
    coeffs = [(-1)**j*comb(W-1,j) for j in range(W)]
    for tick in ticks:
        endpoints = []
        for direction in (-1,1):
            t = arb(tick+direction)/scale
            mid = int(float(t/dt))
            base = mid-W//2+1
            x = t/dt-base
            require(W//2-1 < x and x < W//2 and first<=base and base+W-1<=last,
                    "interpolation cell")
            block = samples[base-first:base-first+W]
            ww = [c/(x-j) for j,c in enumerate(coeffs)]
            endpoints.append(sum(y*w for y,w in zip(block,ww))/sum(ww) + error)
        yield tuple(endpoints)
