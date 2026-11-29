"""An independent rational upper bound for the archimedean part at B=17.

Write T=10000, a=2 and Q=sqrt(d/pi)*(sqrt(d)/(2*pi))**2. The two gamma
factors have (multiplicity m, argument alpha at the central point, slope k)
equal to (1,3/4,1/2) and (2,1/2,1). The archimedean term at t is log Q
plus the sum of m*k*E[Re psi(alpha+i*k*(t+v))] over these factors. The
expectation uses the probability density B*sinc(B*v/2)**2/(2*pi).

The digamma recurrence and positivity of Re(1/(alpha+j+i*y)) permit a
shift to W=alpha+11. Binet's formula (https://dlmf.nist.gov/5.9.E15)
gives Re psi(W+i*y) <= log(W+abs(y))+1/(12*W**2). Indeed, the product
of the two factors W+i*(y+u) and W+i*(y-u) has modulus at least W**2,
and 2*integral u/(exp(2*pi*u)-1) du over the positive reals is 1/12.

The squared sinc is at most min(1,4/(B*v)**2). Splitting its integral at
abs(v)=2/B gives E[sqrt(abs(v))] <= (16/3)*(2/B)**(3/2)*B/(2*pi) < 1.
For t>=T, use log(1+x)<=sqrt(x) and W+k*t <= (t/T)*(W+k*T). The
expectation of log(W+k*abs(t+v)) is at most log(W+k*T)+log(t/T)+1/100,
since sqrt(t+W/k)>=100. Thus Arch(t) <= G+(5/2)*log(t/T).

The signed prime correction C includes the outer factor -2/B from the
explicit formula. For supplied upper bounds on M=sum mu/(4+t**2),
J=sum mu*log(t/T)/(4+t**2) (sums over distinct positive t>T) and C,
the detector contributes at most (2/17*(G*M+5*J/2)+C) before conversion
to variance. The code verifies G by a positive exponential series. The
three input enclosures must be established separately.
"""

from fractions import Fraction


def raw_upper(d: int, mass_upper: Fraction, log_moment_upper: Fraction,
              prime_correction_upper: Fraction) -> Fraction:
    """Return the upper bound before subtracting the known positive pairs."""
    gamma_cap = {23: Fraction(2317, 100), 83: Fraction(251, 10)}[d]
    t_min = 10000
    w_chi = Fraction(47, 4)
    w_f = Fraction(23, 2)
    pi_lower = Fraction(314, 100)  # Archimedes' 223/71 > 3.14.

    # Combine the three logarithms as one half of log(X).
    x_upper = (d**3 * (Fraction(t_min, 2) + w_chi) * (t_min + w_f)**4
               / (16 * pi_lower**5))
    additive = Fraction(5, 200) + 1/(24*w_chi**2) + 2/(12*w_f**2)
    exponent = 2 * (gamma_cap - additive)
    if exponent <= 0:
        raise ArithmeticError("Exponential lower sum requires a positive exponent")
    term = exp_lower = Fraction(1)
    for degree in range(1, 161):
        term *= exponent / degree
        exp_lower += term
    if exp_lower <= x_upper:
        raise ArithmeticError("Gamma-factor cap is too small")
    if mass_upper < 0 or log_moment_upper < 0:
        raise ValueError("Both spectral moments are nonnegative")

    arch_upper = gamma_cap * mass_upper + Fraction(5, 2) * log_moment_upper
    detector_upper = Fraction(2, 17) * arch_upper + prime_correction_upper
    conversion = Fraction(4 * (t_min*t_min + 4), 4 * t_min*t_min + 1)
    return detector_upper * conversion / 18
