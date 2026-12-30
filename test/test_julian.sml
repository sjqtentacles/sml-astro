(* test_julian.sml -- Julian Date / MJD and their inverses.

   The two anchor reference values are pinned exactly:
     JD(2000-01-01 12:00 UT) = 2451545.0   (J2000)
     JD(1970-01-01 00:00 UT) = 2440587.5   (the Unix epoch)
   plus the MJD epoch (1858-11-17 -> JD 2400000.5) and round trips. *)

structure JulianTests =
struct
  open Support
  structure A = Astro

  fun run () =
    let
      val () = Harness.section "Julian Date: anchor reference values"

      val () = checkApprox "J2000 = JD 2000-01-01 12:00 UT = 2451545.0"
                 (2451545.0, A.jdFromDateTime (dt (2000, 1, 1, 12, 0, 0)))
      val () = checkApprox "JD 1970-01-01 00:00 UT = 2440587.5"
                 (2440587.5, A.jdFromDate (date (1970, 1, 1)))
      val () = checkApprox "JD 2000-01-01 00:00 UT = 2451544.5"
                 (2451544.5, A.jdFromDate (date (2000, 1, 1)))
      val () = checkApprox "j2000 constant = 2451545.0" (2451545.0, A.j2000)
      val () = checkApprox "jdUnixEpoch constant = 2440587.5"
                 (2440587.5, A.jdUnixEpoch)

      val () = Harness.section "Modified Julian Date"

      (* MJD epoch: 1858-11-17 00:00 UT -> JD 2400000.5 -> MJD 0 *)
      val () = checkApprox "JD 1858-11-17 = 2400000.5"
                 (2400000.5, A.jdFromDate (date (1858, 11, 17)))
      val () = checkApprox "MJD 1858-11-17 = 0"
                 (0.0, A.mjdFromDate (date (1858, 11, 17)))
      val () = checkApprox "MJD 1970-01-01 = 40587"
                 (40587.0, A.mjdFromDate (date (1970, 1, 1)))

      val () = Harness.section "fractional days and Julian century"

      val () = checkApprox "JD 2000-01-01 06:00 UT = 2451544.75"
                 (2451544.75, A.jdFromDateTime (dt (2000, 1, 1, 6, 0, 0)))
      val () = checkApprox "JD 2000-01-01 18:00 UT = 2451545.25"
                 (2451545.25, A.jdFromDateTime (dt (2000, 1, 1, 18, 0, 0)))
      val () = checkApprox "julianCentury at J2000 = 0" (0.0, A.julianCentury A.j2000)
      val () = checkApprox "julianCentury 36525 days later = 1"
                 (1.0, A.julianCentury (A.j2000 + 36525.0))

      val () = Harness.section "inverse: JD -> civil date(time)"

      val d2000 = A.dateFromJD 2451545.0
      val () = Harness.checkInt "dateFromJD 2451545 year = 2000" (2000, #year d2000)
      val () = Harness.checkInt "dateFromJD 2451545 month = 1" (1, #month d2000)
      val () = Harness.checkInt "dateFromJD 2451545 day = 1" (1, #day d2000)

      val dtJ = A.dateTimeFromJD 2451545.0
      val () = Harness.checkInt "dateTimeFromJD J2000 hour = 12"
                 (12, #hour (#time dtJ))
      val () = Harness.checkInt "dateTimeFromJD J2000 day = 1"
                 (1, #day (#date dtJ))

      (* round trip: JD -> date -> JD recovers the midnight JD *)
      val () = checkApprox "jdFromDate (dateFromJD 2451545) = 2451544.5"
                 (2451544.5, A.jdFromDate (A.dateFromJD 2451545.0))
      val () = checkApprox "JD round trip through datetime"
                 (2440587.5, A.jdFromDateTime (A.dateTimeFromJD 2440587.5))

      (* Expected values from Python's datetime, shifted by whole 400-year
         cycles of 146097 days. JD 0 is noon on -4713-11-24. *)
      val () = Harness.section "dates before 0000-03-01"
      fun ymd {year, month, day} =
        Int.toString year ^ "/" ^ Int.toString month ^ "/" ^ Int.toString day
      val () = Harness.checkString "dateFromJD 0" ("~4713/11/24", ymd (A.dateFromJD 0.0))
      val jd0 = A.dateTimeFromJD 0.0
      val () = Harness.checkString "dateTimeFromJD 0 date" ("~4713/11/24", ymd (#date jd0))
      val () = Harness.checkInt "dateTimeFromJD 0 hour" (12, #hour (#time jd0))
      val () = checkApprox "and back to 0" (0.0, A.jdFromDateTime jd0)
      val () = checkApprox "MJD of 0000-01-01" (~678941.0, A.mjdFromDate (date (0, 1, 1)))
      val () =
        List.app
          (fn (y, m, d, jd) =>
             let val name = ymd (date (y, m, d))
             in
               checkApprox ("jdFromDate " ^ name) (jd, A.jdFromDate (date (y, m, d)));
               Harness.checkString ("dateFromJD of " ^ name) (name, ymd (A.dateFromJD jd))
             end)
          [ (~4800, 1, 1, ~32104.5), (~4713, 11, 24, ~0.5), (~400, 2, 29, 1575021.5)
          , (~1, 12, 31, 1721058.5), (0, 1, 1, 1721059.5), (0, 2, 29, 1721118.5)
          , (0, 3, 1, 1721119.5) ]
      (* every midnight of years -4800 to 0: 4801 years, 1753530 days *)
      fun roundTrips i =
        i >= 1753530 orelse
        let val jd = ~32104.5 + Real.fromInt i
        in Real.== (A.jdFromDate (A.dateFromJD jd), jd) andalso roundTrips (i + 1) end
      val () = Harness.check "round trip of every day, years ~4800 to 0" (roundTrips 0)
    in
      ()
    end
end
