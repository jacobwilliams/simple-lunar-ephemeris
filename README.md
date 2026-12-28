# simple-lunar-ephemeris

The Moon's position and velocity from a short formula: seven sine terms per
axis, fitted to JPL's DE440 ephemeris over 2020 to 2120. Modern Fortran, no
dependencies.

It repeats the method of D. G. Simpson, "An Alternative Lunar Ephemeris Model for
On-Board Flight Software Use" (1999 Flight Mechanics Symposium, NASA GSFC;
[references/slunar.pdf](references/slunar.pdf)), which fitted DE200 over 2000 to
2100.

## Accuracy

Errors against DE440 at 2^20 times from 2020 to 2120:

| Series | Angle, rms | Angle, maximum | Position, rms | Position, maximum |
|---|---|---|---|---|
| This fit | 0.336° | 0.983° | 2443 km | 6450 km |
| Simpson's coefficients | 0.349° | 1.066° | 2528 km | 6880 km |

Accuracy outside 2020 to 2120 has not been tested.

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
pixi run fpm run generate -- --start 2020-01-01 --end 2070-01-01 --terms 10 --output my_series.f90
```

`--help` lists them all.

## How the fit works

Each axis is modeled as a sum of terms `a*sin(w*t + d)`, with `t` in Julian
centuries from J2000. Terms are found one at a time. For a fixed frequency `w`,
the best amplitude and phase have a closed-form least-squares solution, so only
`w` is searched: a coarse scan, then a golden-section search. The term is
subtracted, and the next one is fitted to what remains.

The paper searched a grid over all three parameters, which took about five
months. This fit takes a few seconds.

![Spectrum of each axis, with the fitted terms marked](media/spectrum.png)

The last Z term lies very close to the first one in frequency, closer than 100
years of data can resolve. It corrects the first term and is not a separate lunar
frequency.

![Angle error by number of terms](media/errors_by_terms.png)
