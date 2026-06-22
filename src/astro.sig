(* astro.sig

   Astronomy basics in pure Standard ML, built on the civil-date arithmetic of
   sml-datetime (`structure DateTime`).

   Three groups:

     - Julian Date / Modified Julian Date from a Gregorian date(time), and the
       inverse.  JD counts days (with fraction) from -4712-01-01 12:00 UT; the
       library derives it from sml-datetime's epoch-day / epoch-second count via
       the fixed offset JD(1970-01-01 00:00 UT) = 2440587.5.

     - A Kepler orbit solver: solve Kepler's equation M = E - e sin E for the
       eccentric anomaly E by Newton's method, the true anomaly, the orbital
       radius, and the perifocal (orbital-plane) position from the elements
       (a, e, M).

     - Low-precision solar position from a JD: the Sun's mean and true (ecliptic)
       longitude, the obliquity of the ecliptic, the solar declination, the
       right ascension, and the equation of time, following the standard
       almanac series (good to ~0.01 deg over 1950-2050).

   Everything is pure and deterministic (no FFI, randomness, or wall-clock), so
   results are byte-identical across MLton and Poly/ML.  Angles are returned in
   degrees unless a name says otherwise; the test-suite compares through an
   explicit epsilon. *)

signature ASTRO =
sig
  (* ---- Julian Date ---- *)

  (* JD of 1970-01-01 00:00 UT and 2000-01-01 12:00 UT (J2000), and the MJD
     offset MJD = JD - 2400000.5. *)
  val jdUnixEpoch : real      (* 2440587.5 *)
  val j2000       : real      (* 2451545.0 *)
  val mjdOffset   : real      (* 2400000.5 *)

  (* JD at 00:00 UT of a civil date. *)
  val jdFromDate     : DateTime.date -> real
  (* JD of a civil date-time (UT), including the fractional day. *)
  val jdFromDateTime : DateTime.datetime -> real
  (* Modified Julian Date (JD - 2400000.5) at 00:00 UT of a date. *)
  val mjdFromDate    : DateTime.date -> real

  (* Inverses.  dateFromJD floors to the civil date containing the instant;
     dateTimeFromJD recovers the UT date-time (to the nearest second). *)
  val dateFromJD     : real -> DateTime.date
  val dateTimeFromJD : real -> DateTime.datetime

  (* Centuries of 36525 days since J2000: (jd - 2451545.0) / 36525. *)
  val julianCentury  : real -> real

  (* ---- Kepler orbit ---- *)

  (* Solve M = E - e sin E for the eccentric anomaly E (radians) by Newton's
     method.  `m` is the mean anomaly (radians) and 0 <= e < 1.  For e = 0 this
     returns E = M. *)
  val solveKepler : { m : real, e : real } -> real

  (* True anomaly (radians) from the eccentric anomaly and eccentricity. *)
  val trueAnomaly : { e : real, eccAnomaly : real } -> real

  (* Orbital radius r = a (1 - e cos E). *)
  val orbitRadius : { a : real, e : real, eccAnomaly : real } -> real

  (* Perifocal (orbital-plane) position (x, y) from elements: solves Kepler for
     E given M, then x = a (cos E - e), y = a sqrt(1 - e^2) sin E. *)
  val positionInPlane : { a : real, e : real, m : real } -> real * real

  (* ---- low-precision solar position (input: JD) ---- *)

  (* All in degrees (longitudes normalized to [0, 360); declination in
     [-90, 90]); equation of time in minutes. *)
  val sunMeanLongitude   : real -> real
  val sunMeanAnomaly     : real -> real
  val sunEclipticLongitude : real -> real   (* apparent/true longitude *)
  val obliquity          : real -> real
  val solarDeclination   : real -> real
  val sunRightAscension  : real -> real     (* [0, 360) *)
  val equationOfTime     : real -> real     (* minutes *)

  (* All of the above for one JD. *)
  val sunPosition : real ->
    { meanLongitude   : real
    , trueLongitude   : real
    , declination     : real
    , rightAscension  : real
    , equationOfTime  : real }

  (* ---- angle helpers (degrees) ---- *)
  val deg2rad  : real -> real
  val rad2deg  : real -> real
  val norm360  : real -> real      (* reduce to [0, 360) *)
  val norm180  : real -> real      (* reduce to [-180, 180) *)
end
