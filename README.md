# Contact-Line-101

A minimal, self-contained demonstration of the **moving contact-line singularity**
and how a microscopic cutoff regularises it, following the classical
Cox–Voinov / Voinov-limit description.

This is the companion code to **Figure 6** of

> V. Sanjay, *Singularities in soft matter systems*, Contemporary Physics (2026).

## The physics

A contact line is the curve where liquid, gas, and solid meet. At equilibrium it
is a geometric boundary condition; once it moves, it becomes a hydrodynamic
singularity. The no-slip continuum model makes the viscous bending stress diverge
as the line is approached — the apparent contact angle and the interface curvature
cannot be continued smoothly to zero distance (the **Huh–Scriven paradox**).
Introducing a microscopic cutoff — here a Navier **slip length** `ell_s` — removes
the divergence while preserving the same logarithmic **Voinov** law far from the
line.

`contact_line_voinov.py` integrates the lubrication/Voinov-limit angle equation
on a log-spaced grid for two cases,

```
no-slip :  d(theta^3)/d(ln X) = 3 Ca
slip    :  d(theta^3)/d(ln X) = 3 Ca * X / (X + ell_s)
```

and plots `theta^3(X)` together with the interface curvature
`|kappa| = Ca / (X theta^2)`. It reproduces the small-`X` blow-up of the no-slip
model and the saturation of the slip-regularised model, both recovering the same
large-`X` Voinov logarithm — exactly the four data panels of Figure 6.

## Usage

```bash
python3 contact_line_voinov.py     # writes contact_line_voinov.png
```

Requires `numpy` and `matplotlib`.

## Authors

Aman Bhargava and Vatsal Sanjay — [CoMPhy Lab](https://comphy-lab.org),
Department of Physics, Durham University.

## License

GPL-3.0. See [LICENSE](LICENSE).
