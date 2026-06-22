(* demo.sml

   A deterministic tour of `sml-astro`: it prints the Julian-Date anchors, an
   ephemeris-style table (JD, ecliptic longitude, declination, equation of time)
   for the first of each month of 2026, and a Kepler-orbit table (eccentric and
   true anomaly, radius) for a mildly eccentric orbit.  Every number is a closed
   form or a fixed-iteration solve formatted with `fmtD`, so the output is
   byte-identical under MLton and Poly/ML.

   The full report is written to assets/ephemeris.txt and echoed to stdout.

   Build and run with `make example`. *)

structure A = Astro

fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun fmtD k x =
  let val s = fmt k x
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end

val buf : string list ref = ref []
fun line s = buf := (s ^ "\n") :: !buf

fun padL n s = StringCvt.padLeft #" " n s
fun padR n s = StringCvt.padRight #" " n s

val () = line "=== sml-astro demo =========================================="
val () = line ""
val () = line "Julian Date anchors:"
val () = line ("  JD(1970-01-01 00:00 UT) = " ^ fmt 1 (A.jdFromDate {year=1970,month=1,day=1}))
val () = line ("  JD(2000-01-01 12:00 UT) = " ^ fmt 1 (A.jdFromDateTime
                 {date={year=2000,month=1,day=1}, time={hour=12,minute=0,second=0,nano=0}})
               ^ "   (J2000)")
val () = line ("  MJD(1858-11-17)         = " ^ fmt 1 (A.mjdFromDate {year=1858,month=11,day=17}))
val () = line ""

(* ---- ephemeris table: first of each month, 2026, 00:00 UT ---- *)
val () = line "Solar ephemeris 2026 (00:00 UT, low precision):"
val () = line ("  " ^ padR 12 "date" ^ padL 12 "JD" ^ padL 11 "ecl.lon"
               ^ padL 9 "decl" ^ padL 9 "EoT(min)")
val () =
  let
    fun row m =
      let
        val d = {year=2026, month=m, day=1}
        val jd = A.jdFromDate d
        val iso = DateTime.formatISO d
      in
        line ("  " ^ padR 12 iso
              ^ padL 12 (fmt 1 jd)
              ^ padL 11 (fmtD 3 (A.sunEclipticLongitude jd))
              ^ padL 9 (fmtD 3 (A.solarDeclination jd))
              ^ padL 9 (fmtD 3 (A.equationOfTime jd)))
      end
    fun go m = if m > 12 then () else (row m; go (m + 1))
  in go 1 end
val () = line ""

(* ---- Kepler orbit: e = 0.2, sample mean anomalies over one revolution ---- *)
val ecc = 0.2
val semi = 1.0
val () = line ("Kepler orbit  (a = " ^ fmt 1 semi ^ ", e = " ^ fmt 1 ecc ^ "):")
val () = line ("  " ^ padL 9 "M(deg)" ^ padL 11 "E(deg)" ^ padL 11 "nu(deg)"
               ^ padL 10 "radius")
val () =
  let
    fun row deg =
      let
        val m = A.deg2rad (real deg)
        val eA = A.solveKepler { m = m, e = ecc }
        val nu = A.trueAnomaly { e = ecc, eccAnomaly = eA }
        val r = A.orbitRadius { a = semi, e = ecc, eccAnomaly = eA }
      in
        line ("  " ^ padL 9 (fmtD 1 (real deg))
              ^ padL 11 (fmtD 4 (A.rad2deg eA))
              ^ padL 11 (fmtD 4 (A.norm360 (A.rad2deg nu)))
              ^ padL 10 (fmtD 5 r))
      end
    fun go deg = if deg > 360 then () else (row deg; go (deg + 45))
  in go 0 end
val () = line ""
val () = line "============================================================"

val report = String.concat (List.rev (!buf))
val () =
  let val os = TextIO.openOut "assets/ephemeris.txt"
  in TextIO.output (os, report); TextIO.closeOut os end
val () = print report
