(* astro.sml

   Implementation of ASTRO on top of sml-datetime.  Pure and basis-only beyond
   the vendored sml-datetime. *)

structure Astro :> ASTRO =
struct
  val pi = 3.14159265358979323846

  fun deg2rad d = d * pi / 180.0
  fun rad2deg r = r * 180.0 / pi

  (* reduce to [0, 360); a tiny negative remainder rounds up to 360.0 itself *)
  fun norm360 x =
    let
      val r = Real.rem (x, 360.0)
      val r' = if r < 0.0 then r + 360.0 else r
    in if r' >= 360.0 then 0.0 else r' end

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

  (* Solve for 0 <= m <= pi.  E - e sin E - m is convex there, so from E = pi
     Newton descends to the root without overshooting.  That is slower than the
     guess m + e sin m, which is safe only while e is not close to 1: beyond
     about 0.99 its first step can land where the slope is nearly 0. *)
  fun solveHalf (m, e) =
    let
      val e0 = if e > 0.8 andalso m > 0.0 then pi else m + e * Math.sin m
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

  (* Reduce m to [-pi, pi] and use the odd symmetry.  E - m = e sin E has the
     same period, so it is added back to the caller's m. *)
  fun solveKepler { m, e } =
    let
      val twoPi = 2.0 * pi
      val r = m - twoPi * Real.realFloor (m / twoPi + 0.5)
      val eA = if r < 0.0 then ~ (solveHalf (~r, e)) else solveHalf (r, e)
    in if Real.== (r, m) then eA else m + e * Math.sin eA end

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
