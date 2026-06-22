(* astro.sml

   Implementation of ASTRO on top of sml-datetime.  Pure and basis-only beyond
   the vendored sml-datetime. *)

structure Astro :> ASTRO =
struct
  val pi = 3.14159265358979323846

  fun deg2rad d = d * pi / 180.0
  fun rad2deg r = r * 180.0 / pi

  (* reduce to [0, 360) *)
  fun norm360 x =
    let val r = Real.rem (x, 360.0)
    in if r < 0.0 then r + 360.0 else r end

  (* reduce to [-180, 180) *)
  fun norm180 x =
    let val r = norm360 x
    in if r >= 180.0 then r - 360.0 else r end

  (* ---- Julian Date ---- *)

  val jdUnixEpoch = 2440587.5
  val j2000       = 2451545.0
  val mjdOffset   = 2400000.5

  fun jdFromDate (d : DateTime.date) =
    Real.fromInt (DateTime.toEpochDay d) + jdUnixEpoch

  fun jdFromDateTime (dt : DateTime.datetime) =
    Real.fromLargeInt (DateTime.toEpochSecond dt) / 86400.0 + jdUnixEpoch

  fun mjdFromDate d = jdFromDate d - mjdOffset

  fun dateFromJD jd =
    DateTime.fromEpochDay (Real.floor (jd - jdUnixEpoch))

  fun dateTimeFromJD jd =
    DateTime.fromEpochSecond
      (Real.toLargeInt IEEEReal.TO_NEAREST ((jd - jdUnixEpoch) * 86400.0))

  fun julianCentury jd = (jd - j2000) / 36525.0

  (* ---- Kepler orbit ---- *)

  fun solveKepler { m, e } =
    let
      (* a good initial guess speeds convergence; M itself suffices for e<1 *)
      val e0 = m + e * Math.sin m
      fun iter (eA, k) =
        if k <= 0 then eA
        else
          let
            val f = eA - e * Math.sin eA - m
            val fp = 1.0 - e * Math.cos eA
            val eN = eA - f / fp
          in
            if Real.abs (eN - eA) <= 1.0E~14 then eN else iter (eN, k - 1)
          end
    in iter (e0, 100) end

  fun trueAnomaly { e, eccAnomaly } =
    let
      val s = Math.sqrt (1.0 + e) * Math.sin (eccAnomaly / 2.0)
      val c = Math.sqrt (1.0 - e) * Math.cos (eccAnomaly / 2.0)
    in 2.0 * Math.atan2 (s, c) end

  fun orbitRadius { a, e, eccAnomaly } = a * (1.0 - e * Math.cos eccAnomaly)

  fun positionInPlane { a, e, m } =
    let
      val eA = solveKepler { m = m, e = e }
      val x = a * (Math.cos eA - e)
      val y = a * Math.sqrt (1.0 - e * e) * Math.sin eA
    in (x, y) end

  (* ---- low-precision solar position ---- *)
  (* Standard almanac series (e.g. U.S. Naval Observatory low-precision Sun),
     with the argument n = JD - 2451545.0 (days from J2000). *)

  fun nOf jd = jd - j2000

  fun sunMeanLongitude jd = norm360 (280.460 + 0.9856474 * nOf jd)
  fun sunMeanAnomaly jd   = norm360 (357.528 + 0.9856003 * nOf jd)

  fun sunEclipticLongitude jd =
    let
      val l = sunMeanLongitude jd
      val g = deg2rad (sunMeanAnomaly jd)
    in
      norm360 (l + 1.915 * Math.sin g + 0.020 * Math.sin (2.0 * g))
    end

  fun obliquity jd = 23.439 - 0.0000004 * nOf jd

  fun solarDeclination jd =
    let
      val eps = deg2rad (obliquity jd)
      val lam = deg2rad (sunEclipticLongitude jd)
    in rad2deg (Math.asin (Math.sin eps * Math.sin lam)) end

  fun sunRightAscension jd =
    let
      val eps = deg2rad (obliquity jd)
      val lam = deg2rad (sunEclipticLongitude jd)
      val ra = Math.atan2 (Math.cos eps * Math.sin lam, Math.cos lam)
    in norm360 (rad2deg ra) end

  fun equationOfTime jd =
    let
      (* EoT = mean longitude - apparent right ascension, in time minutes
         (4 minutes per degree); reduced to [-180, 180) so it is the small
         signed offset, not a near-360 wrap. *)
      val l = sunMeanLongitude jd
      val ra = sunRightAscension jd
    in 4.0 * norm180 (l - ra) end

  fun sunPosition jd =
    { meanLongitude  = sunMeanLongitude jd
    , trueLongitude  = sunEclipticLongitude jd
    , declination    = solarDeclination jd
    , rightAscension = sunRightAscension jd
    , equationOfTime = equationOfTime jd }
end
