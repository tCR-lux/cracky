E, nu = 200000.0, 0.3
# Linear piecewise:
eps_p = [0.0, 0.001, 0.005, 0.02, 0.05, 0.10, 0.20, 0.40, 0.80, 1.5]
sig_p   = [400.0, 415.0, 430.0, 460.0, 520.0, 600.0, 690.0, 800.0, 930.0, 1050.0]

eps_p0, sig_p0 = list(eps_p), list(sig_p)

if True:
    # Regenerate smoother with interpolation
    import numpy as np
    from scipy.interpolate import PchipInterpolator

    ep = np.array(eps_p)
    sg = np.array(sig_p)

    # Option A: monotone cubic through your points (C1 continuous, exact at the nodes)
    curve = PchipInterpolator(ep, sg)

    # Option B: Voce + linear fit (smooth everywhere, max error vs your points ~13 MPa)
    # curve = lambda p: 413.25 + 352.36*(1-np.exp(-5.996*p)) + 192.37*p

    eps_p = np.concatenate([np.linspace(0, 0.02, 41), np.linspace(0.02, 1.5, 150)[1:]])
    sig_p = curve(eps_p)
    #eps_tot = sig_p/E + eps_p           # TRACTION expects SIGM(EPSI) with EPSI = total strain
eps_tot = [e + s/E for e, s in zip(eps_p, sig_p)]
