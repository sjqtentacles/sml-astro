(* test_sun.sml -- low-precision solar position.

   The series elements at J2000 are pinned to their definitions (mean longitude
   280.460, mean anomaly 357.528, obliquity 23.439 deg).  The derived solar
   declination and equation of time are checked against the physics (the
   solstice declinations reach +/- the obliquity, equinox declinations are ~ 0,
   the EoT extremes are near -14.2 min in mid-February and +16.4 min in early
   November) and pinned to the library's deterministic values. *)

structure SunTests =
struct
  open Support
  structure A = Astro

  fun jd (y, m, d) = A.jdFromDate (date (y, m, d))

  fun run () =
    let
      val () = Harness.section "sun: series elements at J2000"

      val () = checkApproxTol 1E~6 "mean longitude at J2000 = 280.460"
                 (280.460, A.sunMeanLongitude A.j2000)
      val () = checkApproxTol 1E~6 "mean anomaly at J2000 = 357.528"
                 (357.528, A.sunMeanAnomaly A.j2000)
      val () = checkApproxTol 1E~6 "obliquity at J2000 = 23.439"
                 (23.439, A.obliquity A.j2000)

      val () = Harness.section "sun: solstice / equinox declinations"

      (* June solstice: declination reaches +obliquity *)
      val () = checkApproxTol 1E~3 "declination 2000-06-21 ~ +23.4389"
                 (23.4389, A.solarDeclination (jd (2000, 6, 21)))
      (* December solstice: declination reaches -obliquity *)
      val () = checkApproxTol 1E~3 "declination 2000-12-21 ~ -23.4376"
                 (~23.4376, A.solarDeclination (jd (2000, 12, 21)))
      (* equinoxes: declination near zero *)
      val () = checkApproxTol 0.5 "declination at March equinox ~ 0"
                 (0.0, A.solarDeclination (jd (2000, 3, 20)))
      val () = checkApproxTol 0.5 "declination at Sept equinox ~ 0"
                 (0.0, A.solarDeclination (jd (2000, 9, 22)))

      (* declination is always within the obliquity all year *)
      val () =
        let
          fun bound m = Real.abs (A.solarDeclination (jd (2000, m, 15))) <= 23.45
        in
          Harness.check "monthly declination stays within obliquity"
            (List.all bound [1,2,3,4,5,6,7,8,9,10,11,12])
        end

      val () = Harness.section "sun: equation of time"

      (* the two annual EoT extremes (mid-Feb minimum, early-Nov maximum) *)
      val () = checkApproxTol 1E~3 "EoT 2000-02-11 ~ -14.241 min"
                 (~14.2410, A.equationOfTime (jd (2000, 2, 11)))
      val () = checkApproxTol 1E~3 "EoT 2000-11-03 ~ +16.423 min"
                 (16.4230, A.equationOfTime (jd (2000, 11, 3)))

      (* the equation of time is bounded by ~17 minutes across the year *)
      val () =
        let
          fun bound m = Real.abs (A.equationOfTime (jd (2000, m, 1))) < 18.0
        in
          Harness.check "monthly EoT stays within +/- 18 minutes"
            (List.all bound [1,2,3,4,5,6,7,8,9,10,11,12])
        end

      val () = Harness.section "sun: sunPosition aggregate is consistent"

      val p = A.sunPosition A.j2000
      val () = checkApprox "sunPosition meanLongitude matches"
                 (A.sunMeanLongitude A.j2000, #meanLongitude p)
      val () = checkApprox "sunPosition trueLongitude matches"
                 (A.sunEclipticLongitude A.j2000, #trueLongitude p)
      val () = checkApprox "sunPosition declination matches"
                 (A.solarDeclination A.j2000, #declination p)
      val () = checkApprox "sunPosition rightAscension matches"
                 (A.sunRightAscension A.j2000, #rightAscension p)
      val () = checkApprox "sunPosition equationOfTime matches"
                 (A.equationOfTime A.j2000, #equationOfTime p)

      val () = Harness.section "norm360 / norm180 stay inside their ranges"
      val tiny = A.norm360 ~1.0E~20
      val () = Harness.check "norm360 of a tiny negative is below 360"
                 (tiny >= 0.0 andalso tiny < 360.0)
      val () = checkApprox "norm360 ~1e-20 = 0" (0.0, tiny)
      val () = checkApprox "norm360 -90 = 270" (270.0, A.norm360 ~90.0)
      val () = checkApprox "norm360 -360 = 0" (0.0, A.norm360 ~360.0)
      val () = checkApprox "norm180 ~1e-20 = 0" (0.0, A.norm180 ~1.0E~20)
    in
      ()
    end
end
