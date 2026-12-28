# simple-lunar-ephemeris

The Moon's position and velocity from a short formula: 20 sine terms per axis,
fitted to JPL's DE440 ephemeris over 2020 to 2120. Modern Fortran, no
dependencies.

It builds on the method of D. G. Simpson, "An Alternative Lunar Ephemeris Model
for On-Board Flight Software Use" (1999 Flight Mechanics Symposium, NASA GSFC;
[references/slunar.pdf](references/slunar.pdf)), which fitted 7 terms per axis to
DE200 over 2000 to 2100.

## Accuracy

Errors against DE440 at 2^20 times from 2020 to 2120:

| Series | Angle, rms | Angle, maximum | Position, rms | Position, maximum |
|---|---|---|---|---|
| This fit, 20 terms | 0.039° | 0.172° | 303 km | 1125 km |
| Simpson's coefficients, 7 terms | 0.349° | 1.066° | 2528 km | 6880 km |

Outside the fitted span, the rms angle error stayed between 0.039° and 0.045° in
the periods checked: five decades between 1900 and 2020, and 2120 to 2149.

![Largest angle error in each year](media/yearly_errors.png)

## Use the library

In your `fpm.toml`:

```toml
[dependencies]
simple-lunar-ephemeris = { git = "https://github.com/jacobwilliams/simple-lunar-ephemeris" }
```

```fortran
program example
   use simple_lunar_ephemeris
   implicit none
   type(lunar_series) :: moon
   real(wp) :: t, r(3), v(3)

   moon = de440_series()
   t = century_from_jd(2461405.25_wp)  ! Julian date, TDB
   r = moon%position(t)                ! km
   v = moon%velocity(t)                ! km/s
   print *, r, v
end program example
```

Positions are geometric (no light time or aberration), from Earth's center to the
Moon's, on J2000 equatorial axes. Times are TDB. `simpson_series()` gives the
published coefficients instead.

## Build and test

The compiler, fpm and Python come from [pixi](https://pixi.sh):

```bash
pixi run get-kernels   # download DE440 from NAIF into data/ (31 MB)
pixi run test          # the tests against DE440 are skipped without the kernel
pixi run generate      # refit, and rewrite src/lunar_series_de440.f90
pixi run plots         # refit, and redraw the plots in media/
```

The first build takes longer, because it compiles
[pepper](https://github.com/jacobwilliams/pepper) (reads the kernel) and
[fplotlib](https://github.com/fortran-lang/fplotlib) (draws the plots). Projects
that only use the library need neither.

To fit other dates, another number of terms or another SPK kernel, run the
generator with options:

```bash
pixi run fpm run generate -- --start 2020-01-01 --end 2070-01-01 --terms 30 --output my_series.f90
```

`--help` lists them all.

## How the fit works

Each axis is modeled as a sum of terms `a*sin(w*t + d)`, with `t` in Julian
centuries from J2000. Terms are added one at a time:

1. **Find a term.** For a fixed frequency `w`, the best amplitude and phase have a
   closed-form least-squares solution, so only `w` is searched: a coarse scan up
   to 45,000 rad/century, then a golden-section search.
2. **Re-tune.** All the terms found so far are adjusted together by nonlinear
   least squares.
3. **Subtract** them from the data, and look for the next term in what remains.

The paper has no re-tuning step, and searched a grid over all three parameters,
which took about five months. This fit takes a few seconds.

![Spectrum of each axis, with the fitted terms marked](media/spectrum.png)

Re-tuning matters because a term fitted alone also absorbs part of the terms not
found yet. For the same number of terms, it gives a smaller error:

| Terms per axis | One at a time, rms / maximum | Re-tuned, rms / maximum |
|---|---|---|
| 7 | 0.336° / 0.983° | 0.290° / 0.825° |
| 10 | 0.190° / 0.646° | 0.146° / 0.533° |
| 20 | 0.057° / 0.206° | 0.039° / 0.172° |

`--retune no` gives the one-at-a-time fit of the paper.

![Angle error by number of terms](media/errors_by_terms.png)
