# NIGcdf

Matlab codes for the computation and the asymptotic inversion of the cumulative distribution function of the normal inverse Gaussian (NIG) distribution.

The codes accompany the paper

A. Gil, J. Segura, N. M. Temme, *Analytical expansions and asymptotic inversion of the normal inverse Gaussian cumulative distribution function* (submitted).

## The problem

For parameters α > 0, −α < β < α, μ real and δ > 0, the codes compute

- the cumulative distribution function F(x; α, β, μ, δ) and its complement G = 1 − F;
- the quantile function, that is, the solution x of F(x; α, β, μ, δ) = f, 0 < f < 1, by an asymptotic method with large parameter w = 2αδ, optionally refined with Newton's method.

## Contents

| File | Description |
|------|-------------|
| `Fnig.m` | `[F, G] = Fnig(x, alpha, beta, mu, delta)`: cumulative distribution function F and its complement G = 1 − F. The smaller of the two is computed directly. |
| `NIGinvMatlab.m` | `[x1, x0, x2, xN, nit] = NIGinvMatlab(f, alpha, beta, mu, delta, newton)`: approximations of the quantile with one (`x0`), two (`x1`) and three (`x2`) terms of the asymptotic expansion, and, if `newton = true`, the Newton refinement `xN` started at `x2` (`nit` = number of Newton steps; requires `Fnig.m`). |
| `NIG_inversion_summary.pdf` | Summary of the inversion algorithm: the formulas needed for an implementation, the parameter ranges in which the method is effective, and test values. |
| `test_Fnig.m` | Test of `Fnig.m` against reference values. |
| `test_NIGinv.m` | Test of `NIGinvMatlab.m` against reference values. It also computes the table of numerical tests of the inversion method in the paper and the values given in the summary. |
| `smallzcompa_r.m` | Generates the figure of the paper with the accuracy of the expansion of the auxiliary function U(z, r) for small z, as a function of r. |

All input arguments are scalars.

## Requirements

Matlab, with no additional toolboxes. The script `test_NIGinv.m` uses local functions in scripts (Matlab R2016b or later); `smallzcompa_r.m` uses `yline` and `exportgraphics` (Matlab R2019b or later).

## Usage

```matlab
% cumulative distribution function and its complement
[F, G] = Fnig(8.7, 1.3, 0.1, 8, 0.8)
% F = 0.8336309815, G = 0.1663690185

% quantile: asymptotic approximations and Newton refinement
f = 0.567; alpha = 5.649; beta = 3.575; mu = 2.42; delta = 7.34;
[x1, x0, x2, xN, nit] = NIGinvMatlab(f, alpha, beta, mu, delta, true)
% x0 = 8.704417872, x1 = 8.607062100, x2 = 8.608804012,
% xN = 8.608763998 (nit = 2)
```

To check the installation, run

```matlab
test_Fnig
test_NIGinv
```

The relative errors shown by `test_Fnig` and in the comparison with reference values of `test_NIGinv` should be of order 10⁻¹² or smaller.

## Methods and accuracy

**Cumulative distribution function (`Fnig.m`).** F is written in terms of the complementary error function and an auxiliary function U(z, r), with z = 2α√((x − μ)² + δ²). The function U(z, r) is computed with a convergent expansion for small z, with the trapezoidal rule for intermediate values of z, and with an asymptotic expansion for large z. In our tests the relative error of F (or of G, when G < F) is of order 10⁻¹⁵ in most cases, and smaller than about 10⁻¹² in all cases, including the tails.

**Quantile function (`NIGinvMatlab.m`).** The accuracy of the asymptotic approximations depends mainly on w = 2αδ:

- for w ≳ 100, `x2` gives about four correct digits or more;
- for w ≳ 2, `x1` and `x2` are good starting values for Newton's method, which then needs only a few steps to reach full accuracy;
- for w < 1 the approximations are not accurate.

See `NIG_inversion_summary.pdf` for details.

## How to cite

If you use these codes, please cite the paper above.

## License

The codes are distributed under the BSD 3-Clause License (see `LICENSE`). The document `NIG_inversion_summary.pdf` is distributed under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

## Authors

Amparo Gil, Javier Segura and Nico M. Temme.

