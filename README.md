# sml-astro

[![CI](https://github.com/sjqtentacles/sml-astro/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-astro/actions/workflows/ci.yml)

Astronomy basics in pure Standard ML — Julian Date / Modified Julian Date from
a Gregorian date(time) and back, a Kepler orbit solver (Newton's method for
`M = E − e·sin E`, true anomaly, perifocal position), and a low-precision solar
position (mean / true longitude, obliquity, declination, right ascension, and
equation of time). Built on
[`sml-datetime`](https://github.com/sjqtentacles/sml-datetime) for civil-date
arithmetic. No FFI, no external dependencies, and **deterministic**,
byte-identically under both [MLton](http://mlton.org/) and
[Poly/ML](https://www.polyml.org/).

## Status

- 96 assertions, green on MLton and Poly/ML (byte-identical pass count).
- Basis-library + vendored `sml-datetime` only; deterministic across compilers.
- Vendors `sml-datetime` (Layout B), so the repo builds standalone.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-astro
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-datetime`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-astro/... (via smlpkg)
in
  ...
end
```

This brings `structure Astro` (and the vendored `DateTime`) into scope.

## Quick start

```sml
(* Julian Date *)
val jd0 = Astro.jdFromDate { year = 1970, month = 1, day = 1 }   (* 2440587.5 *)
val j2k = Astro.jdFromDateTime
            { date = { year = 2000, month = 1, day = 1 }
            , time = { hour = 12, minute = 0, second = 0, nano = 0 } } (* 2451545.0 *)
val d   = Astro.dateFromJD 2451545.0          (* { year=2000, month=1, day=1 } *)

(* Kepler's equation: solve M = E - e sin E, then the orbital-plane position *)
val ecc = Astro.solveKepler { m = 0.5, e = 0.1 }       (* ~0.552481 rad *)
val nu  = Astro.trueAnomaly { e = 0.1, eccAnomaly = ecc }
val (x, y) = Astro.positionInPlane { a = 1.0, e = 0.2, m = 0.0 }  (* (0.8, 0.0) *)

(* low-precision Sun from a JD *)
val dec = Astro.solarDeclination j2k          (* ~ -23.0 deg in early January *)
val eot = Astro.equationOfTime  j2k           (* minutes *)
val sun = Astro.sunPosition     j2k           (* the whole record *)
```

## API (`signature ASTRO`)

```sml
(* Julian Date *)
val jdUnixEpoch : real    (* 2440587.5 *)   val j2000 : real    (* 2451545.0 *)
val mjdOffset   : real    (* 2400000.5 *)
val jdFromDate     : DateTime.date     -> real      (* JD at 00:00 UT *)
val jdFromDateTime : DateTime.datetime -> real      (* with fractional day *)
val mjdFromDate    : DateTime.date     -> real
val dateFromJD     : real -> DateTime.date
val dateTimeFromJD : real -> DateTime.datetime
val julianCentury  : real -> real                   (* (jd - J2000)/36525 *)

(* Kepler orbit (angles in radians) *)
val solveKepler     : { m : real, e : real } -> real          (* eccentric anomaly *)
val trueAnomaly     : { e : real, eccAnomaly : real } -> real
val orbitRadius     : { a : real, e : real, eccAnomaly : real } -> real
val positionInPlane : { a : real, e : real, m : real } -> real * real

(* low-precision solar position (input: JD; degrees, EoT in minutes) *)
val sunMeanLongitude     : real -> real
val sunMeanAnomaly       : real -> real
val sunEclipticLongitude : real -> real
val obliquity            : real -> real
val solarDeclination     : real -> real
val sunRightAscension    : real -> real
val equationOfTime       : real -> real
val sunPosition : real ->
  { meanLongitude : real, trueLongitude : real, declination : real
  , rightAscension : real, equationOfTime : real }

(* angle helpers (degrees) *)
val deg2rad : real -> real   val rad2deg : real -> real
val norm360 : real -> real   val norm180 : real -> real
```

### Conventions

- JD is derived from sml-datetime's epoch-day / epoch-second count via the fixed
  offset `JD(1970-01-01 00:00 UT) = 2440587.5`, so `JD(2000-01-01 12:00 UT) =
  2451545.0` (J2000) and `MJD = JD − 2400000.5` (MJD epoch 1858-11-17).
  `dateFromJD` floors to the civil date containing the instant;
  `dateTimeFromJD` recovers the UT date-time to the nearest second.
- `solveKepler {m, e}` (with `0 ≤ e < 1`) returns `E` solving `M = E − e·sin E`
  by Newton iteration; `e = 0` gives `E = M`. `positionInPlane` solves for `E`
  then returns the perifocal `x = a(cos E − e)`, `y = a·√(1−e²)·sin E`;
  `orbitRadius = a(1 − e·cos E)`.
- The solar series is the standard low-precision almanac model (argument
  `n = JD − 2451545.0`): mean longitude `280.460 + 0.9856474·n`, mean anomaly
  `357.528 + 0.9856003·n`, ecliptic longitude with the `1.915·sin g +
  0.020·sin 2g` equation of center, obliquity `23.439 − 4e−7·n`. It is good to
  about 0.01° over 1950–2050. Longitudes are normalized to `[0, 360)`;
  the equation of time (`4·(L − α)`, reduced to `[−180, 180)`) is in minutes.
- Everything is pure and deterministic: no FFI, randomness, or wall-clock, so
  the same inputs produce the same reals on every run, machine, and compiler.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml (writes assets/ephemeris.txt)
make clean
```

Both compilers run the same strict-TDD suite, seeded with closed-form vectors:
the J2000 / Unix-epoch / MJD anchor JDs and round trips, the Kepler residual
`M = E − e·sin E ≈ 0` (with the `e = 0`, `M = π`, and published `E(0.1, 0.5) ≈
0.552481` cases), circular-orbit uniform motion, and the solar series pinned
both to its definition at J2000 and to the physics (solstice declinations
`≈ ±23.44°`, near-zero equinox declinations, the `≈ −14.2 min` / `+16.4 min`
equation-of-time extremes).

## Example

`make example` prints the JD anchors, a 2026 solar ephemeris, and a Kepler-orbit
table (output is byte-identical under MLton and Poly/ML, and committed to
[`assets/ephemeris.txt`](assets/ephemeris.txt)):

```
=== sml-astro demo ==========================================

Julian Date anchors:
  JD(1970-01-01 00:00 UT) = 2440587.5
  JD(2000-01-01 12:00 UT) = 2451545.0   (J2000)
  MJD(1858-11-17)         = 0.0

Solar ephemeris 2026 (00:00 UT, low precision):
  date                  JD    ecl.lon     decl EoT(min)
  2026-01-01     2461041.5    280.568  -23.015   -3.332
  2026-02-01     2461072.5    312.126  -17.156  -13.489
  2026-03-01     2461100.5    340.409   -7.663  -12.409
  2026-04-01     2461131.5     11.282    4.463   -4.014
  2026-05-01     2461161.5     40.650   15.016    2.829
  2026-06-01     2461192.5     70.543   22.024    2.208
  2026-07-01     2461222.5     99.204   23.116   -3.811
  2026-08-01     2461253.5    128.787   18.060   -6.390
  2026-09-01     2461284.5    158.589    8.348   -0.160
  2026-10-01     2461314.5    187.834   -3.107   10.191
  2026-11-01     2461345.5    218.573  -14.358   16.411
  2026-12-01     2461375.5    248.791  -21.763   11.171

Kepler orbit  (a = 1.0, e = 0.2):
     M(deg)     E(deg)    nu(deg)    radius
        0.0     0.0000     0.0000   0.80000
       45.0    54.3066    64.2717   0.88331
       90.0   101.2394   112.3394   1.03898
      135.0   142.0475   148.6343   1.15770
      180.0   180.0000   180.0000   1.20000
      225.0   217.9525   211.3657   1.15770
      270.0   258.7606   247.6606   1.03898
      315.0   305.6934   295.7283   0.88331
      360.0   360.0000     0.0000   0.80000

============================================================
```

The ephemeris tracks the seasons (negative declination and the January / July
equation-of-time swings), and the Kepler table shows the radius running from
periapsis `a(1−e) = 0.8` at `M = 0°` to apoapsis `a(1+e) = 1.2` at `M = 180°`.

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
