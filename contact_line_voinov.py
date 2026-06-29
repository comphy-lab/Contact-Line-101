#!/usr/bin/env python3
"""
contact_line_voinov.py
======================

A minimal, self-contained demonstration of the moving-contact-line singularity
and its regularisation, following the classical Cox--Voinov / Voinov-limit
description. Companion code to Figure 6 of

    V. Sanjay, "Singularities in soft matter systems", Contemporary Physics (2026).

A contact line is the curve where liquid, gas and solid meet. Once it moves, the
no-slip continuum model makes the viscous bending stress diverge as the line is
approached: the apparent contact angle theta(X) and the interface curvature
kappa(X) cannot be continued smoothly to X -> 0 (the Huh--Scriven paradox).
Introducing a microscopic cutoff -- here a Navier slip length ell_s -- removes the
divergence while preserving the same logarithmic (Voinov) law far from the line.

This script integrates the lubrication/Voinov-limit angle equation on a
log-spaced grid in the distance X from the contact line, for two cases:

    no-slip :  d(theta^3)/d(ln X) = 9 Ca
    slip    :  d(theta^3)/d(ln X) = 9 Ca * X / (X + ell_s)

and plots theta^3(X) and the curvature |kappa(X)| = 3 Ca / (X theta^2). The
no-slip curvature blows up as X -> 0; the slip-regularised curvature saturates at
a finite inner value; both recover the large-X Voinov logarithm outside the cutoff.

Authors: Aman Bhargava, Vatsal Sanjay (CoMPhy Lab, Durham University).
License: GPL-3.0.
"""
from __future__ import annotations

import numpy as np

# --- physical parameters -----------------------------------------------------
CA = 0.01          # capillary number, Ca = mu U / gamma
X_MIN = 1.0e-3     # inner limit of the log grid (in units of the slip length)
X_MAX = 1.0e5      # outer limit
SLIP_LENGTH = 1.0  # Navier slip length ell_s, sets the inner cutoff
N = 2000           # number of grid points


def _cumtrapz(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Cumulative trapezoidal integral of y(x), with a leading zero."""
    out = np.zeros_like(y)
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))
    return out


def integrate() -> dict[str, np.ndarray]:
    """Integrate theta^3(X) for the no-slip and slip-regularised contact lines."""
    x = np.geomspace(X_MIN, X_MAX, N)
    logx = np.log(x)

    # No-slip: a constant 9 Ca per unit ln X -> Voinov logarithm; kappa -> inf.
    theta3_start = 1.0 + 9.0 * CA * np.log(np.e * X_MIN)
    theta3_no_slip = theta3_start + _cumtrapz(np.full_like(x, 9.0 * CA), logx)
    theta_no_slip = theta3_no_slip ** (1.0 / 3.0)
    kappa_no_slip = 3.0 * CA / (x * theta_no_slip**2)

    # Slip: the forcing rolls off below ell_s -> finite inner angle and curvature.
    rhs_slip = 9.0 * CA * x / (x + SLIP_LENGTH)
    theta3_slip = 1.0 + _cumtrapz(rhs_slip, logx)
    theta_slip = theta3_slip ** (1.0 / 3.0)
    kappa_slip = 3.0 * CA / ((x + SLIP_LENGTH) * theta_slip**2)

    return dict(
        x=x,
        theta3_no_slip=theta3_no_slip, kappa_no_slip=kappa_no_slip,
        theta3_slip=theta3_slip, kappa_slip=kappa_slip,
    )


def main() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = integrate()
    fig, ax = plt.subplots(2, 2, figsize=(9, 6), constrained_layout=True)
    ax[0, 0].semilogx(d["x"], d["theta3_no_slip"], color="tab:blue")
    ax[0, 0].set(title="no-slip", ylabel=r"$\theta^3$")
    ax[0, 1].loglog(d["x"], d["kappa_no_slip"], color="tab:red")
    ax[0, 1].set(title=r"no-slip: $|\kappa|$ blows up as $X\to0$", ylabel=r"$|\kappa|$")
    ax[1, 0].semilogx(d["x"], d["theta3_slip"], color="tab:blue")
    ax[1, 0].set(title="slip-regularised", xlabel=r"$X/\ell_s$", ylabel=r"$\theta^3$")
    ax[1, 1].loglog(d["x"], d["kappa_slip"], color="tab:red")
    ax[1, 1].set(title=r"slip: $|\kappa|$ saturates", xlabel=r"$X/\ell_s$", ylabel=r"$|\kappa|$")
    fig.suptitle(f"Cox--Voinov contact line, Ca = {CA}")
    fig.savefig("contact_line_voinov.png", dpi=200)
    print("wrote contact_line_voinov.png")


if __name__ == "__main__":
    main()
