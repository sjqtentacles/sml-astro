(* test_kepler.sml -- Kepler's equation solver and orbital-plane position.

   The solver returns E with M = E - e sin E to rounding (the residual is
   pinned).  Edge cases: e = 0 gives E = M (and the true anomaly equals M), and
   M = pi gives E = pi for any e.  For a circular orbit (e = 0) the motion is
   uniform: the perifocal position has constant radius a and polar angle M. *)

structure KeplerTests =
struct
  open Support
  structure A = Astro

  val pi = 3.14159265358979323846

  fun residual (m, e) =
    let val eA = A.solveKepler { m = m, e = e }
    in eA - e * Math.sin eA - m end

  fun run () =
    let
      val () = Harness.section "Kepler: e = 0 and symmetry"

      val () = checkApprox "e=0 gives E = M (M=1.0)"
                 (1.0, A.solveKepler { m = 1.0, e = 0.0 })
      val () = checkApprox "M=0 gives E = 0"
                 (0.0, A.solveKepler { m = 0.0, e = 0.5 })
      val () = checkApproxTol 1E~12 "M=pi gives E = pi (any e)"
                 (pi, A.solveKepler { m = pi, e = 0.5 })

      val () = Harness.section "Kepler: residual M = E - e sin E is ~ 0"

      val () = checkApproxTol 1E~10 "residual e=0.1 M=0.5" (0.0, residual (0.5, 0.1))
      val () = checkApproxTol 1E~10 "residual e=0.5 M=1.0" (0.0, residual (1.0, 0.5))
      val () = checkApproxTol 1E~10 "residual e=0.9 M=0.3" (0.0, residual (0.3, 0.9))
      val () = checkApproxTol 1E~10 "residual e=0.2 M=2.0" (0.0, residual (2.0, 0.2))
      val () = checkApproxTol 1E~10 "residual e=0.7 M=3.0" (0.0, residual (3.0, 0.7))

      val () = Harness.section "Kepler: e close to 1"

      val () = checkApproxTol 1E~6 "E(e=0.999, M=0.11) = 0.879912"
                 (0.879912, A.solveKepler { m = 0.11, e = 0.999 })
      (* the residual over M = k pi / 2000, k = 0 .. 2000, both signs *)
      fun solved e =
        List.all
          (fn k =>
             let val m = pi * Real.fromInt k / 2000.0
             in Real.abs (residual (m, e)) <= 1E~10
                andalso Real.abs (residual (~m, e)) <= 1E~10 end)
          (List.tabulate (2001, fn k => k))
      val () = Harness.check "residual sweep e=0.8" (solved 0.8)
      val () = Harness.check "residual sweep e=0.81" (solved 0.81)
      val () = Harness.check "residual sweep e=0.995" (solved 0.995)
      val () = Harness.check "residual sweep e=0.999" (solved 0.999)
      val () = Harness.check "residual sweep e=0.999999" (solved 0.999999)
      val () = checkApprox "M=0 gives E = 0 (e=0.999)"
                 (0.0, A.solveKepler { m = 0.0, e = 0.999 })
      val () = checkApproxTol 1E~12 "M=pi gives E = pi (e=0.999)"
                 (pi, A.solveKepler { m = pi, e = 0.999 })

      val () = Harness.section "Kepler: M outside [-pi, pi]"

      val base = A.solveKepler { m = 1.0, e = 0.999 }
      val () = checkApprox "E(M + 2 pi) = E(M) + 2 pi"
                 (base + 2.0 * pi, A.solveKepler { m = 1.0 + 2.0 * pi, e = 0.999 })
      val () = checkApprox "E(M - 6 pi) = E(M) - 6 pi"
                 (base - 6.0 * pi, A.solveKepler { m = 1.0 - 6.0 * pi, e = 0.999 })
      val () = checkApprox "residual e=0.5 M=104" (0.0, residual (104.0, 0.5))
      val () = checkApprox "e=0 gives E = M (M=100)"
                 (100.0, A.solveKepler { m = 100.0, e = 0.0 })

      val () = Harness.section "Kepler: published value e=0.1, M=0.5"

      (* the classic worked example: E approx 0.552481 rad *)
      val () = checkApproxTol 1E~4 "E(e=0.1, M=0.5) ~ 0.552481"
                 (0.552481, A.solveKepler { m = 0.5, e = 0.1 })

      val () = Harness.section "true anomaly"

      (* e = 0: true anomaly equals the eccentric anomaly (= M) *)
      val () = checkApproxTol 1E~12 "e=0: nu = E"
                 (1.2, A.trueAnomaly { e = 0.0, eccAnomaly = 1.2 })
      (* at E=0 and E=pi the true anomaly equals E for any e (apsides) *)
      val () = checkApproxTol 1E~12 "nu(E=0) = 0"
                 (0.0, A.trueAnomaly { e = 0.6, eccAnomaly = 0.0 })
      val () = checkApproxTol 1E~12 "nu(E=pi) = pi"
                 (pi, A.trueAnomaly { e = 0.6, eccAnomaly = pi })
      (* for e>0 the true anomaly leads the eccentric anomaly before apoapsis *)
      val () = Harness.check "nu > E for 0 < E < pi when e > 0"
                 (A.trueAnomaly { e = 0.5, eccAnomaly = 1.0 } > 1.0)

      val () = Harness.section "circular orbit (e=0): uniform motion"

      val a = 2.0
      fun checkUniform m =
        let
          val (x, y) = A.positionInPlane { a = a, e = 0.0, m = m }
          val r = Math.sqrt (x * x + y * y)
          val ang = Math.atan2 (y, x)
        in
          checkApproxTol 1E~9 ("circular radius = a at M=" ^ Real.fmt (StringCvt.FIX (SOME 2)) m) (a, r);
          checkApproxTol 1E~9 ("circular x = a cos M at M=" ^ Real.fmt (StringCvt.FIX (SOME 2)) m) (a * Math.cos m, x);
          checkApproxTol 1E~9 ("circular polar angle = M at M=" ^ Real.fmt (StringCvt.FIX (SOME 2)) m) (m, ang)
        end
      val () = checkUniform 0.5
      val () = checkUniform 1.0
      val () = checkUniform 2.0

      (* orbitRadius identity at periapsis (E=0): r = a(1-e) *)
      val () = checkApproxTol 1E~12 "periapsis radius = a(1-e)"
                 (a * (1.0 - 0.3), A.orbitRadius { a = a, e = 0.3, eccAnomaly = 0.0 })
      val () = checkApproxTol 1E~12 "apoapsis radius = a(1+e)"
                 (a * (1.0 + 0.3), A.orbitRadius { a = a, e = 0.3, eccAnomaly = pi })
    in
      ()
    end
end
