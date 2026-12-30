(* specfun.sml -- pure Standard ML special functions.

   Implementation notes
   --------------------
   * lgamma: Lanczos approximation (g = 7, 9-term series), with the reflection
     formula  G(x) G(1-x) = pi / sin(pi x)  for the left half-plane.
   * gamma: the Lanczos product, with its power split in two halves around the
     exponential so that no intermediate overflows before the final result does,
     and reflection for x < 1/2.
   * lbeta and the prefactors of the incomplete functions: for large arguments
     the differences of log-gammas are written out with Stirling's formula, so
     that the big terms cancel on paper and not in rounded arithmetic.
   * gammaIncP/Q: the textbook split -- a power series for x < a+1 and a
     Lentz-evaluated continued fraction for x >= a+1 -- each driven to a fixed
     relative tolerance.  For a < 1 and x < 1.1, where Q can be tiny, Q comes
     from its own series and not from 1 - P.
   * erf/erfc: expressed through the regularized incomplete gamma so the far
     tail of erfc stays accurate (erfc x = Q(1/2, x^2) for x >= 0), instead of
     the catastrophic  1 - erf x.
   * erfInv: a closed-form initial guess refined by Newton's method on erf, or
     on erfc for |y| > 1/2, run to a fixed tolerance.
   * betaInc: the prefactor  x^a (1-x)^b / (a B(a,b))  times a Lentz continued
     fraction, taking the  I_x(a,b) = 1 - I_{1-x}(b,a)  branch for fast
     convergence.

   Every loop terminates on a value tolerance (never a wall-clock or fixed
   step count that could diverge between compilers); the incomplete functions
   raise NoConvergence rather than return an unconverged value.  Only +,-,*,/ and the
   Basis `Math` functions are used, so output is deterministic and identical
   under MLton and Poly/ML. *)

structure Specfun :> SPECFUN =
struct
  exception NoConvergence

  val eps = 1E~15

  val pi = 3.14159265358979323846

  (* Smallest positive value used to dodge division-by-zero in the Lentz
     continued-fraction recurrences. *)
  val fpmin = 1E~300

  fun sqr (x : real) = x * x

  (* c0 - r c1 + r^2 c2 - ...   A loop over a list, since Poly/ML 5.9 fails to
     compile the same thing written out as one deep expression. *)
  fun alternating (coeffs, r) =
    List.foldr (fn (c, acc) => c - r * acc) 0.0 coeffs

  (* --- ln and exp near 1 and 0 ---------------------------------------- *)

  (* ln (1 + x) and exp x - 1 for small x: the rounding error of 1 + x, or of
     exp x, is divided out again. *)
  fun log1p x =
    let val u = 1.0 + x
    in
      if Real.== (u, 1.0) then x
      else if Real.== (u, Real.posInf) then u
      else Math.ln u * (x / (u - 1.0))
    end

  fun expm1 x =
    let val u = Math.exp x
    in
      if Real.== (u, 1.0) then x
      else if Real.abs x > 1.0 then u - 1.0
      else (u - 1.0) * (x / Math.ln u)
    end

  (* ln q - x,  where q = 1 + x.  Near x = 0 it is about -x^2/2 and would cancel
     away; there r = x / (2 + x) gives  ln q = 2 atanh r  and  2 r - x = - x r.
     The caller passes q too, since 1 + x has few digits left near x = -1. *)
  fun lnMinus (q, x) =
    if x < ~0.5 orelse x > 1.0 then Math.ln q - x
    else
      let
        val r = x / (2.0 + x)
        val r2 = r * r
        (* sum of r^2k / (2k+3);  r^2 <= 1/9 *)
        fun go (k, pow, acc) =
          let val acc' = acc + pow / k
          in if Real.== (acc, acc') then acc else go (k + 2.0, pow * r2, acc') end
      in
        2.0 * r * r2 * go (5.0, r2, 1.0 / 3.0) - x * r
      end

  (* --- Lanczos log-gamma (g = 7) ------------------------------------- *)

  (* Coefficients for g = 7, n = 9 (Godfrey / Numerical Recipes). *)
  val lanczosG = 7.0
  val lanczos =
    [ 0.99999999999980993
    , 676.5203681218851
    , ~1259.1392167224028
    , 771.32342877765313
    , ~176.61502916214059
    , 12.507343278686905
    , ~0.13857109526572012
    , 9.9843695780195716E~6
    , 1.5056327351493116E~7 ]

  (* Sum of the Lanczos series  A_g(z) = c0 + sum_{k>=1} c_k / (z + k),
     evaluated at the shifted argument z. *)
  fun lanczosSum z =
    let
      fun go ([], _, acc) = acc
        | go (c :: cs, k, acc) = go (cs, k + 1.0, acc + c / (z + k))
    in
      case lanczos of
        c0 :: rest => go (rest, 1.0, c0)
      | [] => 0.0
    end

  val halfLog2pi = 0.918938533204672742   (* 0.5 * ln(2 pi) *)

  (* log-gamma for x >= 0.5 via the Lanczos approximation; it loses digits as x
     approaches 0. *)
  fun lgammaPos x =
    let
      val a = lanczosSum (x - 1.0)
      val t = x - 1.0 + lanczosG + 0.5
    in
      if Real.== (x, Real.posInf) then x
      else halfLog2pi + (x - 0.5) * Math.ln t - t + Math.ln a
    end

  (* For x >= 10, the rest of Stirling's formula:
       ln G(x) = (x - 1/2) ln x - x + ln(2 pi)/2 + lgammaCorr x *)
  val stirling =
    [ 1.0 / 12.0, 1.0 / 360.0, 1.0 / 1260.0, 1.0 / 1680.0, 1.0 / 1188.0
    , 691.0 / 360360.0, 1.0 / 156.0 ]
  fun lgammaCorr x =
    alternating (stirling, 1.0 / (x * x)) / x

  (* ln G(1 + x) for 0 <= x, accurate relative to its size also near 0:
     - ln (1 + x) + (1 - euler) x + sum over k >= 2 of (-x)^k (zeta k - 1) / k *)
  val zetaTerms =      (* zeta k - 1 for k = 2, 3, ... *)
    [ 0.64493406684822643647, 0.2020569031595942854, 0.082323233711138191516
    , 0.036927755143369926331, 0.017343061984449139715, 0.0083492773819228268398
    , 0.0040773561979443393787, 0.0020083928260822144179, 0.00099457512781808533715
    , 0.0004941886041194645587, 0.00024608655330804829864, 0.00012271334757848914675
    , 0.000061248135058704829259, 0.000030588236307020493552 ]
  fun lgamma1p x =
    if x > 0.2 then lgammaPos (1.0 + x)
    else
      let
        fun go ([], _, _, acc) = acc
          | go (z :: zs, k, pow, acc) = go (zs, k + 1.0, ~x * pow, acc + pow * z / k)
      in
        0.4227843350984671393935 * x + go (zetaTerms, 2.0, x * x, 0.0) - log1p x
      end

  (* gamma valid for x >= 0.5 via the Lanczos approximation. *)
  fun gammaPos x =
    let
      val a = lanczosSum (x - 1.0)
      val t = x - 1.0 + lanczosG + 0.5
      val sqrt2pi = 2.50662827463100050242
    in
      if x > 171.63 then Real.posInf       (* past the largest real *)
      else
        let val p = Math.pow (t, (x - 0.5) / 2.0)
        in sqrt2pi * p * Math.exp (~t) * a * p end
    end

  (* --- trigonometric helpers for the reflection formulas ------------- *)

  (* x = n + f with n an integer and |f| <= 1/2.  The subtraction is exact, so
     pi * f keeps the digits that pi * x would lose near an integer. *)
  fun splitInt x =
    let val n = Real.realRound x in (n, x - n) end

  (* sin (pi x);  exactly 0 at the integers. *)
  fun sinPi x =
    let
      val (n, f) = splitInt x
      val odd = not (Real.== (n, 2.0 * Real.realTrunc (n / 2.0)))
      val s = Math.sin (pi * f)
    in
      if odd then ~s else s
    end

  (* tan (pi x) *)
  fun tanPi x = Math.tan (pi * #2 (splitInt x))

  fun isPole x = x <= 0.0 andalso Real.== (x, Real.realRound x)

  (* G(x) for all non-pole reals, using reflection for the left half-plane. *)
  fun gamma x =
    if x >= 0.5 then gammaPos x
    else if isPole x then raise Domain
    else pi / (sinPi x * gammaPos (1.0 - x))

  (* ln |G(x)|;  +infinity at the poles. *)
  fun lgamma x =
    if x >= 0.5 then lgammaPos x
    else if isPole x then Real.posInf
    else
      (* reflection: ln|G(x)| = ln(pi / |sin(pi x)|) - ln|G(1-x)| *)
      Math.ln (pi / Real.abs (sinPi x)) - lgammaPos (1.0 - x)

  (* With q large, ln G(q) - ln G(p+q) is a small difference of large numbers,
     so there both are replaced by Stirling's formula and combined. *)
  fun lbeta (a, b) =
    let
      val p = Real.min (a, b)
      val q = Real.max (a, b)
      val s = p + q
      fun lnQ () = log1p (~p / s)                              (* ln (q / s) *)
    in
      if Real.== (q, Real.posInf) andalso p > 0.0 then Real.negInf
      else if p >= 10.0 then
        lgammaCorr p + lgammaCorr q - lgammaCorr s
        + halfLog2pi - 0.5 * Math.ln q
        + (p - 0.5) * Math.ln (p / s) + q * lnQ ()
      else if q >= 10.0 andalso s >= 10.0 then
        lgamma p + (lgammaCorr q - lgammaCorr s)
        + (p - p * Math.ln s + (q - 0.5) * lnQ ())
      else lgamma a + lgamma b - lgamma s
    end

  (* The sign of G(x): negative between -1 and 0, -3 and -2, and so on. *)
  fun gammaSign x =
    let val n = Real.realFloor x
    in
      if x > 0.0 orelse Real.== (n, 2.0 * Real.realTrunc (n / 2.0)) then 1.0
      else ~1.0
    end

  (* infinite, with no particular sign, if a or b is a pole *)
  fun beta (a, b) =
    let val size = Math.exp (lbeta (a, b))
    in
      if isPole a orelse isPole b then size
      else gammaSign a * gammaSign b * gammaSign (a + b) * size
    end

  (* --- digamma (psi) ------------------------------------------------- *)

  val digammaTerms =
    [ 1.0 / 12.0, 1.0 / 120.0, 1.0 / 252.0, 1.0 / 240.0, 1.0 / 132.0
    , 691.0 / 32760.0, 1.0 / 12.0 ]

  (* psi via the asymptotic series, pushing the argument up with the
     recurrence  psi(x) = psi(x+1) - 1/x  until x >= 10, and reflection
     psi(1-x) - psi(x) = pi cot(pi x)  for the left half-plane. *)
  fun digamma x =
    if isPole x then raise Domain
    else if x < 0.5 then
      digamma (1.0 - x) - pi / tanPi x
    else
      let
        fun shift (y, acc) =
          if y < 10.0 then shift (y + 1.0, acc - 1.0 / y) else (y, acc)
        val (y, acc) = shift (x, 0.0)
        val inv = 1.0 / y
        val inv2 = inv * inv
        (* ln y - 1/(2y) - 1/(12 y^2) + 1/(120 y^4) - 1/(252 y^6) + 1/(240 y^8)
           - 1/(132 y^10) + 691/(32760 y^12) - 1/(12 y^14) *)
        val tail = inv2 * alternating (digammaTerms, inv2)
      in
        acc + Math.ln y - 0.5 * inv - tail
      end

  val psi = digamma

  (* --- regularized incomplete gamma --------------------------------- *)

  (* Generous, compiler-independent iteration ceiling.  The series/continued
     fractions below need the most steps when x is near its mean, about
     7.5 sqrt a there, so the ceiling grows with the square root of the largest
     shape parameter.  It is a real, clamped, because it would not fit MLton's
     32-bit int for a huge shape. *)
  fun maxIter shape = Real.min (500.0 + 10.0 * Math.sqrt shape, 1E8)

  (* Is an iteration over?  Yes once it has converged, or if the arguments made
     it NaN, which no further step can change. *)
  fun finished (converged, value, n, limit) =
    converged orelse Real.isNan value
    orelse (if n >= limit then raise NoConvergence else false)

  (* x^a e^-x / G(a+1).  For large a the exponent is a small difference of
     terms the size of a ln a, which Stirling's formula reduces to
     a (ln (x/a) - x/a + 1). *)
  fun gammaPrefix (a, x) =
    if a >= 10.0 then
      Math.exp (a * lnMinus (x / a, (x - a) / a) - lgammaCorr a) / Math.sqrt (2.0 * pi * a)
    else Math.exp (a * Math.ln x - x - lgamma1p a)

  (* Lower series for P(a,x), valid (and fast-converging) for x < a+1. *)
  fun gammaP_series (a, x) =
    let
      val limit = maxIter a
      fun go (n, ap, del, sum) =
        let
          val ap' = ap + 1.0
          val del' = del * x / ap'
          val sum' = sum + del'
        in
          if finished (Real.abs del' < Real.abs sum' * eps, sum', n, limit) then sum'
          else go (n + 1.0, ap', del', sum')
        end
    in
      go (0.0, a, 1.0, 1.0) * gammaPrefix (a, x)
    end

  (* Q(a,x) for small a and x, where P may be next to 1:
       P = x^a / G(a+1) * (1 + a sum over n >= 1 of (-x)^n / (n! (a+n))). *)
  fun gammaQ_small (a, x) =
    let
      val l = a * Math.ln x - lgamma1p a
      fun go (n, pow, acc) =
        let
          val pow' = ~x * pow / n
          val acc' = acc + pow' / (a + n)
        in if Real.== (acc, acc') then acc else go (n + 1.0, pow', acc') end
    in
      ~(expm1 l) - Math.exp l * a * go (1.0, 1.0, 0.0)
    end

  (* Upper continued fraction for Q(a,x) (Lentz), valid for x >= a+1. *)
  fun gammaQ_cf (a, x) =
    let
      val limit = maxIter a
      val b0 = x + 1.0 - a
      val c0 = 1.0 / fpmin
      val d0 = 1.0 / b0
      fun go (n, i, b, c, d, h) =
        let
          val an = ~i * (i - a)
          val b' = b + 2.0
          val d1 = an * d + b'
          val d2 = if Real.abs d1 < fpmin then fpmin else d1
          val c1 = b' + an / c
          val c2 = if Real.abs c1 < fpmin then fpmin else c1
          val d3 = 1.0 / d2
          val del = d3 * c2
          val h' = h * del
        in
          if finished (Real.abs (del - 1.0) < eps, h', n, limit) then h'
          else go (n + 1.0, i + 1.0, b', c2, d3, h')
        end
      val h = go (0.0, 1.0, b0, c0, d0, d0)
    in
      gammaPrefix (a, x) * a * h
    end

  (* P(a,x) where a or x is NaN or infinite, which the expansions cannot take;
     NaN if both are infinite. *)
  fun atLimit (a, x) =
    if Real.isFinite a andalso not (Real.isNan x) then 1.0
    else if Real.isFinite x andalso not (Real.isNan a) then 0.0
    else (a - a) + (x - x)

  fun gammaIncP (a, x) =
    if x < 0.0 orelse a <= 0.0 then raise Domain
    else if Real.== (x, 0.0) then 0.0
    else if not (Real.isFinite a andalso Real.isFinite x) then atLimit (a, x)
    else if x < a + 1.0 then gammaP_series (a, x)
    else 1.0 - gammaQ_cf (a, x)

  fun gammaIncQ (a, x) =
    if x < 0.0 orelse a <= 0.0 then raise Domain
    else if Real.== (x, 0.0) then 1.0
    else if not (Real.isFinite a andalso Real.isFinite x) then 1.0 - atLimit (a, x)
    else if a < 1.0 andalso x < 1.1 then gammaQ_small (a, x)
    else if x < a + 1.0 then 1.0 - gammaP_series (a, x)
    else gammaQ_cf (a, x)

  (* --- error functions ----------------------------------------------- *)

  val sqrtPi = 1.77245385090551602730

  (* erf x = sign(x) P(1/2, x^2);  erfc x = Q for x >= 0, else 2 - erfc(-x).
     x^2 loses its digits to underflow for tiny x, where the first term of the
     series is exact to rounding, and overflows for huge x, where both functions
     have long reached their limits (erfc 28 is below the smallest real). *)
  fun erf x =
    if Real.abs x < 1E~8 then 2.0 * x / sqrtPi
    else if x > 28.0 then 1.0
    else if x < ~28.0 then ~1.0
    else if x > 0.0 then gammaIncP (0.5, x * x)
    else ~(gammaIncP (0.5, x * x))

  fun erfc x =
    if x > 28.0 then 0.0
    else if x < ~28.0 then 2.0
    else if x >= 0.0 then gammaIncQ (0.5, x * x)
    else 1.0 + gammaIncP (0.5, x * x)

  (* --- inverse error function ---------------------------------------- *)

  fun erfInv y =
    if Real.== (y, 0.0) then 0.0
    else if y >= 1.0 then Real.posInf
    else if y <= ~1.0 then Real.negInf
    else
      let
        (* Winitzki's closed-form initial guess. *)
        val a = 0.147
        val w = Real.abs y
        val ln1 = Math.ln ((1.0 - w) * (1.0 + w))
        val t1 = 2.0 / (pi * a) + ln1 / 2.0
        val sign = if y < 0.0 then ~1.0 else 1.0
        val x0 = Math.sqrt (Math.sqrt (t1 * t1 - ln1 / a) - t1)
        (* Newton refinement on f(x) = erf x - w, f'(x) = (2/sqrt pi) e^{-x^2},
           driven to a fixed tolerance (max 12 steps as a safety bound).  Near
           w = 1 erf x is too coarse, so there f is written as
           (1 - w) - erfc x, where 1 - w is exact. *)
        fun refine (x, n) =
          if n = 0 then x
          else
            let
              val fx = if w > 0.5 then (1.0 - w) - erfc x else erf x - w
              val dfx = 2.0 / sqrtPi * Math.exp (~(x * x))
              val x' = x - fx / dfx
            in
              if Real.abs (x' - x) < eps * (1.0 + Real.abs x') then x'
              else refine (x', n - 1)
            end
      in
        sign * refine (x0, 12)
      end

  (* --- regularized incomplete beta ----------------------------------- *)

  (* a - (a+b) x, the distance of x from the mean, without the rounding error of
     1 - x (which is exact for x >= 1/2) *)
  fun betaDist (a, b, x) =
    if x <= 0.5 then a - (a + b) * x else (a + b) * (1.0 - x) - b

  (* Continued fraction for I_x(a,b)'s core, Lentz-evaluated: every second
     convergent of the one in Numerical Recipes (`betacf`), in the form of
     Didonato and Morris (1992).  Its terms do not cancel for x below the mean. *)
  fun betaCF (a, b, x) =
    let
      val dist = betaDist (a, b, x)
      val limit = maxIter (Real.max (a, b))
      fun guard v = if Real.abs v < fpmin then fpmin else v
      fun scaled m = m * (b - m) * x / (a + 2.0 * m - 1.0)
      (* m - 1 first: a + m would lose the digits of an a near 0 *)
      fun numerator m =
        scaled m * ((a + (m - 1.0)) * (a + b + (m - 1.0)) * x / (a + 2.0 * m - 1.0))
      fun denominator m =
        m + scaled m + (a + m) * (dist + 1.0 + m * (2.0 - x)) / (a + 2.0 * m + 1.0)
      fun go (n, m, c, d, f) =
        let
          val an = numerator m
          val bn = denominator m
          val d' = 1.0 / guard (bn + an * d)
          val c' = guard (bn + an / c)
          val del = c' * d'
          val f' = f * del
        in
          if finished (Real.abs (del - 1.0) < eps, f', n, limit) then f'
          else go (n + 1.0, m + 1.0, c', d', f')
        end
      val f0 = guard (a * (dist + 1.0) / (a + 1.0))
    in
      a / go (0.0, 1.0, f0, 0.0, f0)
    end

  (* x^a (1-x)^b / B(a,b).  For large a and b, with d = a - (a+b) x, the exponent is written as
     a (ln (1 - d/a) + d/a) + b (ln (1 + d/b) - d/b), which does not cancel. *)
  fun betaPrefix (a, b, x) =
    let
      val s = a + b
      val y = 1.0 - x
    in
      if a >= 10.0 andalso b >= 10.0 then
        let val d = betaDist (a, b, x)
        in
          Math.sqrt (a / s * b / (2.0 * pi))
          * Math.exp (a * lnMinus (x / a * s, ~d / a) + b * lnMinus (y / b * s, d / b)
                      + (lgammaCorr s - lgammaCorr a - lgammaCorr b))
        end
      else
        let
          val lnX = if x <= 0.5 then Math.ln x else log1p (~y)
          val lnY = if x <= 0.5 then log1p (~x) else Math.ln y
        in Math.exp (a * lnX + b * lnY - lbeta (a, b)) end
    end

  (* I_x(a,b), 0 < x < 1, where an argument is NaN or a shape is infinite, which
     the expansion cannot take: all the mass is at 1 for a = inf, and at 0 for
     b = inf; NaN if both are infinite. *)
  fun betaLimit (a, b, x) =
    if Real.isNan x orelse Real.isNan a orelse Real.isNan b then x + a + b
    else if Real.isFinite b then 0.0
    else if Real.isFinite a then 1.0
    else a - a

  fun betaInc (a, b, x) =
    if a <= 0.0 orelse b <= 0.0 then raise Domain
    else if x < 0.0 orelse x > 1.0 then raise Domain
    else if Real.== (x, 0.0) then 0.0
    else if Real.== (x, 1.0) then 1.0
    else if not (Real.isFinite a andalso Real.isFinite b) orelse Real.isNan x then
      betaLimit (a, b, x)
    else
      let
        val bt = betaPrefix (a, b, x)
      in
        if x < (a + 1.0) / (a + b + 2.0) then
          bt * betaCF (a, b, x) / a
        else
          1.0 - bt * betaCF (b, a, 1.0 - x) / b
      end
end
