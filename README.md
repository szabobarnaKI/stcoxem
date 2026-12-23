# stcoxem

**Version 1.2.0** (22 December 2026)  
Author: Barna Szabo-Soderberg, Karolinska Institutet

`stcoxem` fits the Cox proportional hazards model with a shared gamma frailty,
the model of `stcox, shared()`, by the EM algorithm of Klein (1992),
implemented in Mata for large data. Stata 16 or later; so far tested on Stata 19 only, and
feedback about tests on earlier versions is appreciated.

* Estimates (coefficients, frailty variance theta, frailties, baseline hazard,
  log likelihood) agree with `stcox, shared()`.
* Also allows `strata()`, `vce(robust)`, `vce(cluster)`, `vce(bootstrap)`,
  `vce(none)` (fastest, point estimates only), and pweights (set with `stset`).
* Time-varying coefficients with `tvc()` and `texp()`, as in `stcox`, without
  splitting the data.
* Bootstrap replications in several Stata processes at once with `parallel()`
  (Windows; on Linux and Mac with `forceparallel`, untested). Results are the
  same as without it. Short bootstraps gain little.
* Standard error of theta from the profile likelihood (default), and an
  optional profile-likelihood confidence interval (`plci`).
* Results are stored as `stcox, shared()` stores them, so `predict`, `estat`,
  `stcurve`, `margins`, `test`, `lrtest`, and the other postestimation
  commands of `stcox` work after `stcoxem` (after `tvc()`, those that `stcox`
  allows after `tvc()`, plus `predict, effects`).

## Installation

```stata
net install stcoxem, from("https://raw.githubusercontent.com/szabobarnaKI/stcoxem/main/") replace
```

or

```stata
net from "https://szabobarnaki.github.io/stcoxem/"
```

## Example

```stata
webuse catheter
stset time, failure(infect)
stcoxem age female, shared(patient)
predict nu, effects
estat phtest
stcoxem age female, shared(patient) tvc(female) texp(ln(_t))
```

See `help stcoxem` and `help stcoxem postestimation`.

## Files

| File | Content |
|---|---|
| `stcoxem.ado` | the command (with its Mata code) |
| `stcoxem_p.ado` | `predict` after fits with pweights or `tvc()` |
| `stcoxem.jar` | used by `parallel()` |
| `stcoxem.sthlp` | help |
| `stcoxem_postestimation.sthlp` | help for postestimation |

## Reference

Klein, J. P. 1992. Semiparametric estimation of random effects using the Cox
model based on the EM algorithm. *Biometrics* 48: 795-806.
