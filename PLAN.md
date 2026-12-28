# Plan: simple lunar ephemeris fitted to DE440

## Goal

Recreate the method of D. G. Simpson, "An Alternative Lunar Ephemeris Model for
On-Board Flight Software Use" (1999 Flight Mechanics Symposium, NASA GSFC;
[references/slunar.pdf](references/slunar.pdf)) in modern Fortran, built with
gfortran and fpm.

The paper fits the Moon's geocentric position to short sine series. For each
axis (X, Y, Z):

    X_n(t) = sum over m of a_nm * sin(w_nm * t + d_nm)

This project repeats the fit with a newer ephemeris and a later time span:

| | Paper | This project |
|---|---|---|
| Ephemeris | DE200 | DE440 (`de440s.bsp`) |
| Span | 2000 to 2100 | 2020-01-01 to 2120-01-01 TDB |
| Terms per axis | 7 | 7 (adjustable) |
| Frame | mean equator and equinox of J2000 | SPICE `J2000` |
| `t` | Julian centuries from J2000 | same |

`t` stays referred to J2000 (JD 2451545.0 TDB), so the new coefficients can
replace the published ones in existing code. It runs from 0.2 to 1.2 here.

## Method

The paper searched a 3-D grid over amplitude, frequency and phase, which took
about five months. For a fixed frequency, the best amplitude and phase have a
closed-form least-squares solution, so only the frequency has to be searched.

For each axis, starting with the sampled coordinate as the residual:

1. Scan w on a coarse grid (2 rad/century, up to 20,000) and keep the value that
   reduces the squared residual most.
2. Refine w by golden-section search.
3. Solve for the sine and cosine coefficients, then convert them to a and d.
4. Subtract the term from the residual, and repeat for the next term.

## Prototype results

A throwaway prototype of this method, using DE440 from NAIF, gave the results
below. The errors are over 2^20 points from 2020 to 2120.

| 7 terms per axis | Angle error, rms / max | Position error, rms / max |
|---|---|---|
| Paper's coefficients | 0.349 / 1.066 deg | 2528 / 6880 km |
| New fit | 0.336 / 0.983 deg | 2443 / 6450 km |

- The gain is small because the number of terms limits accuracy, not the
  ephemeris.
- The fit took about 4 s with the axes in parallel, or 12 s serially.
- As a check on the method, the same error calculation with DE200 over 2000 to
  2100 reproduced the paper's 0.341 deg rms and 1.033 deg maximum.

New fit by number of terms:

| Terms | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Angle rms (deg) | 5.833 | 2.431 | 1.362 | 0.909 | 0.604 | 0.427 | 0.336 |
| Angle max (deg) | 9.653 | 5.829 | 3.615 | 2.421 | 1.695 | 1.213 | 0.983 |

## Dependencies

| Need | Choice | Used by |
|---|---|---|
| Read DE440 | [pepper](https://github.com/jacobwilliams/pepper), tag `0.2.0` | generator, tests |
| Plots | [fplotlib](https://github.com/fortran-lang/fplotlib), pinned commit (no library release tags yet) | generator |
| Kernel download | Python, standard library only | setup |
| Frequency search and fit | own code | library |

The library itself has no dependencies. pepper and fplotlib belong to the
generator executable, so projects that use only the library do not download
them. The prototype confirmed this with the following `fpm.toml` settings:

```toml
[build]
auto-executables = false

[[executable]]
name = "generate"
source-dir = "app"
main = "main.f90"
[executable.dependencies]
pepper = { git = "https://github.com/jacobwilliams/pepper", tag = "0.2.0" }
fplotlib = { git = "https://github.com/fortran-lang/fplotlib", rev = "af88f2d5f25c36e9c0fa25f1b17b3adce063a8c9" }

# fpm compiles dependencies with the root package's flags. pepper needs
# -frecursive and -ffp-contract=off.
[features]
platform.gfortran.flags = "-O3 -fopenmp -frecursive -ffp-contract=off"

[profiles]
default = ["platform"]
```

The tests also use pepper, as a dev-dependency.

## Kernel data

Kernels come only from NAIF, through a script in this repository. They are never
taken from another local project, and never committed.

- **Script:** `tools/get_kernels.py`, run with `pixi run get-kernels`. Python is
  added to `pixi.toml`.
- **File:** [`de440s.bsp`](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp),
  saved in `data/`. It is the only kernel needed.
- **Checks:** file size and SHA-256.
- **Reruns:** a valid file is skipped and a corrupted one is replaced. Downloads
  go to a `.part` file first, so an interrupted run cannot leave a bad kernel.

| Size | 32,726,016 bytes |
|---|---|
| SHA-256 | `c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2` |
| MD5 (published by NAIF) | `3917ee56769db332790c751e2168843d` |

`.gitignore`:

```
/build/
/data/
*.bsp
*.bsp.part
```

## Steps

- [x] **1. Project setup.** `fpm.toml` (dependencies and flags above, license),
      `pixi.toml` (Python, tasks) and `.gitignore`.
- [x] **2. Kernel download.** `tools/get_kernels.py` and its pixi task.
- [x] **3. Evaluator** (`src/`). A series type with any number of terms per axis,
      position, and analytic velocity. Includes the new coefficients and the
      paper's.
- [x] **4. Fitter** (`src/`). The method above. Takes arrays of times and
      coordinates, returns terms, and does no file access.
- [x] **5. Generator** (`app/`).
  - Get geometric Moon-from-Earth states with
    `ctx%spkgeo(301, et, 'J2000', 399, state, lt)`, where `et` is TDB seconds
    from J2000. No leap-second kernel is needed.
  - Fit 2^16 points and check errors on 2^20 points.
  - Write the coefficients as a Fortran module, with enough digits in w and d
    for `t` up to 1.2.
  - Options for kernel path, dates and number of terms. The default kernel is
    `data/de440s.bsp`. If it is missing, stop and say to run
    `pixi run get-kernels`.
- [x] **6. Plots** (`app/`, turned on by an option).
  - Spectrum of X, Y and Z with the fitted frequencies marked, like the paper's
    Figure 1. It reuses the frequency scan, so no FFT is needed. Apply a Hann
    window, for the plot only, to sharpen the peaks.
  - Maximum angle error per year, new fit against the paper's coefficients.
  - Error against number of terms.
  - Check that axis labels are not clipped, as they were in the trial plots. Try
    `tight_layout` or `bbox_inches="tight"`.
- [x] **7. Tests** (`test/`).
  - Without the kernel: recover known synthetic sinusoids, match
    [references/slunar.f90](references/slunar.f90) with the paper's
    coefficients, and check velocity against finite differences.
  - With the kernel: reproduce the errors in "Prototype results". If the kernel
    is missing, print a clear "skipped" message.
- [x] **8. README.** Download, build, usage, results and plots.

## Follow-up: 20 terms and re-tuning

Done after the steps above, which used 7 terms fitted one at a time:

- [x] **Wider frequency scan.** It now goes up to 45,000 rad/century and uses
      every point. The Moon has terms of up to 760 km above the old limit of
      20,000, and skipping points made faster motion appear as false peaks.
- [x] **Re-tuning.** All terms are adjusted together after each one is added. The
      Z term 7 described under "Risks" no longer appears.
- [x] **20 terms per axis by default.** The error is 0.039 deg rms and 0.172 deg
      maximum over 2020 to 2120. It stayed between 0.039 and 0.045 deg rms in
      the periods checked outside that span, between 1900 and 2149.

The method, results and risks in the rest of this file describe the 7-term plan.
The [README](README.md) describes the current state.

## Risks

- **Z term 7 is not a real lunar frequency.** It is 8399.116 rad/century in the
  paper and 8398.267 in the new fit. Both are much closer to term 1 (8399.67)
  than 100 years of data can resolve, about 6.3 rad/century. The term mostly
  corrects term 1, so a joint refinement may be unstable there.
- **Accuracy outside 2020 to 2120 is untested.** The frequencies come purely from
  a curve fit.
- **pepper and fplotlib are young.** Their interfaces may change, so both stay
  pinned.
