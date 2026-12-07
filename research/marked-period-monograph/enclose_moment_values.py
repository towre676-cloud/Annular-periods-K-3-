#!/usr/bin/env python3
"""Validated weight-family values at s=8 with elementary tail bounds."""
import argparse
import json
from pathlib import Path

from flint import acb, arb, ctx


def as_text(x):
    return str(x)


def legendre_table(c, count):
    values = [arb(1),c]
    for j in range(1,count-1):
        values.append(((2*j+1)*c*values[-1] - j*values[-2])/(j+1))
    return values[:count]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    ctx.prec = 720
    half = arb(1)/2
    c = arb(4)
    h = 1/(c+(c*c-1).sqrt())
    g = 1/(arb(7)+arb(48).sqrt())
    t = -g.log()
    tau = g/h
    terms = 190
    polynomials = legendre_table(c,terms)
    rows = []
    for z in [arb(-1)/4,arb(0), arb(1)/4]:
        d = half-z
        absolute = h**d*d.gamma()*half.gamma()/(d+half).gamma()*(h*h).hypgeom_2f1(half,d,d+half)/8
        marked_mid = sum((p*g**j/(j+d) for j,p in enumerate(polynomials)),arb(0))*g**d/8
        marked_err = g**d*tau**terms/(8*(terms+d)*(1-tau))
        marked = marked_mid+arb(0,marked_err.upper())
        # Remove both endpoint powers before independent complex-ball quadrature.
        # For P set y=(g/h)v^4. For A set y=(1-v^2)^4.
        v = tau
        power = int(round(float(4*d-1)))
        tol = arb(2)**-190
        def marked_integrand(t,analytic):
            y=v*t**4
            return t**power/((1-y)*(1-h*h*y)).sqrt(analytic=analytic)
        def absolute_integrand(t,analytic):
            w=1-t*t
            q=4-6*t*t+4*t**4-t**6
            return w**power/(q*(1-h*h*w**4)).sqrt(analytic=analytic)
        marked_quad=acb.integral(marked_integrand,0,1,rel_tol=tol,abs_tol=tol)*g**d/2
        absolute_quad=acb.integral(absolute_integrand,0,1,rel_tol=tol,abs_tol=tol)*h**d
        if not (marked_quad.real.overlaps(marked) and absolute_quad.real.overlaps(absolute)
                and marked_quad.imag.contains(0) and absolute_quad.imag.contains(0)):
            raise ArithmeticError("independent ball quadrature disagrees")
        if max(marked_quad.real.rad(),absolute_quad.real.rad()) >= arb(2)**-175:
            raise ArithmeticError("quadrature enclosure too wide")
        if marked.rad()>=arb(2)**-145:
            raise ArithmeticError("enclosure too wide")
        rows.append({"weight":str(float(z)),"half_period_div_i":as_text(absolute),
                     "marked_period_div_i":as_text(marked),"marked_tail_upper":as_text(marked_err.upper()),
                     "marked_quadrature_div_i":str(marked_quad),
                     "half_quadrature_div_i":str(absolute_quad)})
    z = arb(1)/4
    rhs = arb.pi()*(arb.pi()*z).tan()*(-arb(3)/2).hypgeom_2f1(half-z,half+z,1)/8
    def absolute(z):
        d=half-z
        return h**d*d.gamma()*half.gamma()/(d+half).gamma()*(h*h).hypgeom_2f1(half,d,d+half)/8
    defect=absolute(z)-absolute(-z)-rhs
    if not defect.contains(0) or defect.rad()>=arb(2)**-600:
        raise ArithmeticError("odd reflection test failed")
    # n=0,...,5 moment enclosures by exact integration of each exponential tail:
    # integral_t^infty v^n e^{-a v} dv = e^{-at} sum n!/(n-r)! t^{n-r}/a^{r+1}.
    from math import factorial
    moments=[]
    for n in range(6):
        def coeff(a):
            return sum((factorial(n)*t**(n-r)/(factorial(n-r)*a**(r+1)) for r in range(n+1)),arb(0))
        val=sum((p*g**j*coeff(arb(j)+half) for j,p in enumerate(polynomials)),arb(0))*g.sqrt()/8
        tail=g.sqrt()*tau**terms*coeff(arb(terms)+half)/(8*(1-tau))
        enclosure=val+arb(0,tail.upper())
        if enclosure.rad() >= arb(2)**-135:
            raise ArithmeticError("moment enclosure too wide")
        moments.append({"n":n,"marked_moment_div_i":as_text(enclosure),"absolute_tail_upper":as_text(tail.upper())})
    data={"s":8,"prec_bits":ctx.prec,"terms":terms,"h0":str(h),"exp_minus_tP":str(g),
          "normalized_values":rows,"odd_reflection_defect":str(defect),"moments":moments,
          "proved_radius_bounds":{"marked_values":"2^-145","marked_moments":"2^-135","reflection_defect":"2^-600","quadrature":"2^-175"}}
    out=json.dumps(data,indent=2)+"\n"
    if args.output:
        args.output.write_text(out)
    else:
        print(out,end="")


if __name__=="__main__":
    main()
