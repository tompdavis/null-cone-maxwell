"""Independent checks of the derived mode-variance formula (workstream C).

Claims checked (all hbar=c=1, Heaviside-Lorentz):
 (1) <E_i(x)E_j(y)> = (2 n_i n_j - delta_ij) / (pi^2 |x-y|^4),  n = (x-y)/|x-y|
     (checked against the k-space form int d^3k/(2pi)^3 (k/2)(delta - kk/k^2) e^{ik.x}
      via a regulated radial integral).
 (2) Radial-radial kernel on two spheres:  <E_r(x) E_r(y)> = sum_l (2l+1)/(4pi) P_l(cos th) C_l(r,r')
     with C_l(r,r') = l(l+1) Q_l(z) / (2 pi r^2 r'^2),  z = (r^2+r'^2)/(2 r r') = cosh ln(r/r').
     Checked by projecting (1) onto P_l numerically (mpmath).
 (3) Same C_l from the TM-multipole k-integral:
     C_l = (l(l+1)/pi) int dk k^3 j_l(kr) j_l(kr') / (k r k r')   (TE modes have E_r = 0).
 (4) Heine-type integral Q_l(cosh eta) = int_eta^inf e^{-(l+1/2)t} (2cosh t - 2cosh eta)^{-1/2} dt.
"""
import mpmath as mp
mp.mp.dps = 30

# ---- (1) position-space correlator vs k-space, regulated with e^{-k a}
# trace part: int d^3k/(2pi)^3 k e^{ik.x} e^{-ka}  -> compare with -1/(pi^2 x^4) as a->0
def trace_k(x, a):
    # int d^3k/(2pi)^3 k e^{-ka} e^{ikx} = (1/(2 pi^2 x)) int_0^inf k^2 sin(kx) e^{-ka} dk
    f = lambda k: k**2*mp.sin(k*x)*mp.exp(-k*a)
    return mp.quadosc(f, [0, mp.inf], omega=x)/(2*mp.pi**2*x) if a == 0 else \
        mp.quad(f, [0, mp.inf])/(2*mp.pi**2*x)
x = mp.mpf('1.3')
for a in ['1e-2', '1e-3']:
    a = mp.mpf(a)
    # closed form of the regulated integral: Im[ 2/(a-ix)^3 ]/(2 pi^2 x)
    exact = mp.im(2/(a-1j*x)**3)/(2*mp.pi**2*x)
    print('(1) trace, a=%s: closed-form regulated %.12e  a->0 target %.12e'
          % (a, exact, -1/(mp.pi**2*x**4)))

# ---- (2) projection of the position-space correlator
def G(r, rp, c):
    d2 = r*r + rp*rp - 2*r*rp*c
    xr = r - rp*c          # xhat . (x-y) * ... : x.(x-y)/r = r - rp c
    yr = r*c - rp          # yhat.(x-y)
    # n_i n_j xhat_i yhat_j = xr*yr/d2 ; xhat.yhat = c
    return (2*xr*yr/d2 - c)/(mp.pi**2*d2**2)

def Cl_proj(l, r, rp):
    return 2*mp.pi*mp.quad(lambda c: G(r, rp, c)*mp.legendre(l, c), [-1, 0, 0.9, 0.99, 1])

def Cl_formula(l, r, rp):
    z = (r*r + rp*rp)/(2*r*rp)
    return l*(l+1)*mp.legenq(l, 0, z, type=3).real/(2*mp.pi*r**2*rp**2)

for (l, r, rp) in [(0, 1, 1.4), (1, 1, 1.4), (2, 1, 1.25), (5, 1, 1.3), (3, 2.0, 1.1)]:
    r, rp = mp.mpf(r), mp.mpf(rp)
    print('(2) l=%d r=%s rp=%s  projection %.15e  formula %.15e' % (l, r, rp, Cl_proj(l, r, rp), Cl_formula(l, r, rp)))

# ---- (3) k-space TM formula
def Cl_k(l, r, rp):
    f = lambda k: l*(l+1)/mp.pi * k**3 * mp.besselj(l+0.5, k*r)*mp.besselj(l+0.5, k*rp) * \
        mp.pi/(2*mp.sqrt(k*r*k*rp)) / (k*r*k*rp)
    return mp.quadosc(f, [0, mp.inf], omega=(abs(r-rp))/2)
for (l, r, rp) in [(1, 1, 1.5), (3, 1, 1.5)]:
    r, rp = mp.mpf(r), mp.mpf(rp)
    print('(3) l=%d  k-integral %.12e  formula %.12e' % (l, Cl_k(l, r, rp), Cl_formula(l, r, rp)))

# ---- (4) Heine integral
for l in [1, 4, 30]:
    for eta in ['0.01', '0.3', '1.5']:
        eta = mp.mpf(eta)
        # t = eta + u^2 removes the endpoint singularity
        I = mp.quad(lambda u: 2*u*mp.exp(-(l+0.5)*(eta+u*u))/mp.sqrt(4*mp.sinh(u*u/2)*mp.sinh(eta+u*u/2)) if u > 0
                    else 2/mp.sqrt(2*mp.sinh(eta))*mp.exp(-(l+0.5)*eta), [0, 0.1, 1, mp.inf])
        print('(4) l=%d eta=%s Heine %.15e legenq %.15e' % (l, eta, I, mp.legenq(l, 0, mp.cosh(eta), type=3).real))
