(* support.sml -- shared helpers for the sml-astro tests.

   Every quantity is floating point, so the suite compares against analytic /
   published values through an explicit epsilon (`approx`) rather than string or
   structural equality: `Real.toString` differs between MLton and Poly/ML.  A
   tight `eps` (1e-9) pins exact identities (the J2000 / Unix-epoch JDs, the
   Kepler residual, e = 0 cases); the low-precision solar series is checked with
   its own physically-motivated tolerances inline. *)

structure Support =
struct
  val eps = 1E~9

  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  fun date (y, m, d) : DateTime.date = { year = y, month = m, day = d }
  fun dt (y, mo, d, h, mi, s) : DateTime.datetime =
    { date = { year = y, month = mo, day = d }
    , time = { hour = h, minute = mi, second = s, nano = 0 } }
end
