(* stats.sml

   Implementation of `STATS` as a functor over a `sml-prng` RANDOM generator,
   plus a default `Stats` instantiated with SplitMix64.

   Everything is Basis-library `real`/`int` arithmetic threaded through pure
   helpers, so results are deterministic and identical under MLton and
   Poly/ML. The special functions (erfc, log-gamma, the regularized incomplete
   gamma and beta) come from the vendored sml-specfun. *)

functor StatsFn (R : RANDOM) :> STATS where type rng = R.state =
struct
  type rng = R.state

  exception Empty
  exception BadParam of string

  (* conditions are written so that a NaN parameter fails them *)
  fun require (ok, what) = if ok then () else raise BadParam what

  val pi = Math.pi

  (* ---- descriptive statistics ---- *)

  fun sum xs = List.foldl (op +) 0.0 xs

  fun count xs = real (List.length xs)

  fun mean xs =
    case xs of
      [] => raise Empty
    | _  => sum xs / count xs

  (* Sum of squared deviations from the mean. *)
  fun ss xs =
    let val m = mean xs
    in List.foldl (fn (x, acc) => acc + (x - m) * (x - m)) 0.0 xs end

  (* Are all elements equal?  `ss` cannot tell: the computed mean of a constant
     list need not equal its element (0.1 three times), which leaves a tiny
     positive sum. *)
  fun isConstant [] = true
    | isConstant (x :: xs) = List.all (fn y => Real.== (x, y)) xs

  fun variancePop xs =
    case xs of [] => raise Empty | _ => ss xs / count xs

  fun variance xs =
    case xs of
      []  => raise Empty
    | [_] => raise Empty
    | _   => ss xs / (count xs - 1.0)

  fun stddevPop xs = Math.sqrt (variancePop xs)
  fun stddev xs = Math.sqrt (variance xs)

  (* Ascending merge sort on a real list (Basis-only, stable). *)
  fun sorted xs =
    let
      fun merge ([], ys) = ys
        | merge (xs, []) = xs
        | merge (x :: xs, y :: ys) =
            if x <= y then x :: merge (xs, y :: ys)
            else y :: merge (x :: xs, ys)
      fun split [] = ([], [])
        | split [a] = ([a], [])
        | split (a :: b :: rest) =
            let val (l, r) = split rest in (a :: l, b :: r) end
      fun msort [] = []
        | msort [a] = [a]
        | msort ys =
            let val (l, r) = split ys
            in merge (msort l, msort r) end
    in
      msort xs
    end

  fun minimum xs =
    case xs of [] => raise Empty | y :: ys => List.foldl Real.min y ys
  fun maximum xs =
    case xs of [] => raise Empty | y :: ys => List.foldl Real.max y ys

  (* Linear-interpolation quantile (R/NumPy "type 7"). *)
  fun quantile q xs =
    case xs of
      [] => raise Empty
    | _  =>
        let
          val () = require (q >= 0.0 andalso q <= 1.0, "quantile: q must be in [0,1]")
          val arr = Array.fromList (sorted xs)
          val n = Array.length arr
          val h = real (n - 1) * q
          val lo = Real.floor h
          val frac = h - real lo
          val xl = Array.sub (arr, lo)
        in
          if lo + 1 < n
          then xl + frac * (Array.sub (arr, lo + 1) - xl)
          else xl
        end

  fun median xs = quantile 0.5 xs

  (* ---- distributions ---- *)

  (* P(X <= k) for a mass function that rises up to its mean and falls after
     it.  Sums away from k into the nearer tail, until the terms no longer
     count, so about sqrt(mean) terms and never a total above 1. *)
  fun cumulative (mass, mean) k =
    let
      fun tail (i, step, acc) =
        if i < 0 then acc
        else
          let val t = mass i
          in if t <= 1E~20 * acc then acc else tail (i + step, step, acc + t) end
      val p =
        if real k <= mean then tail (k, ~1, 0.0)
        else 1.0 - (tail (k, 1, 0.0) - mass k)
    in
      Real.max (0.0, Real.min (1.0, p))
    end

  structure Normal =
  struct
    type param = { mu : real, sigma : real }

    fun check { mu, sigma } =
      ( require (Real.isFinite mu, "Normal: mu must be finite")
      ; require (sigma > 0.0, "Normal: sigma must be > 0") )

    fun pdf (par as { mu, sigma }) x =
      let
        val () = check par
        val z = (x - mu) / sigma
      in Math.exp (~0.5 * z * z) / (sigma * Math.sqrt (2.0 * pi)) end

    fun cdf (par as { mu, sigma }) x =
      ( check par
      (* erfc, not 1 + erf, which cancels in the lower tail *)
      ; 0.5 * Specfun.erfc ((mu - x) / (sigma * Math.sqrt 2.0)) )

    (* Box-Muller: two uniforms -> one standard normal. *)
    fun sample (par as { mu, sigma }) s =
      let
        val () = check par
        val (u1, s1) = R.real01 s
        val (u2, s2) = R.real01 s1
        (* guard ln 0 at the open end of [0,1) *)
        val u1' = if u1 <= 0.0 then 1.0E~300 else u1
        val z = Math.sqrt (~2.0 * Math.ln u1') * Math.cos (2.0 * pi * u2)
      in
        (mu + sigma * z, s2)
      end
  end

  structure Binomial =
  struct
    type param = { n : int, p : real }

    fun check { n, p } =
      ( require (n >= 0, "Binomial: n must be >= 0")
      ; require (p >= 0.0 andalso p <= 1.0, "Binomial: p must be in [0,1]") )

    (* C(n,k) computed multiplicatively in reals. *)
    fun choose (n, k) =
      let
        val k = Int.min (k, n - k)
        fun loop (i, acc) =
          if i > k then acc
          else loop (i + 1, acc * real (n - k + i) / real i)
      in
        loop (1, 1.0)
      end

    (* The loop in `choose` overflows from n = 1021 on, and the powers of p
       underflow, so larger n go through logarithms. *)
    fun mass { n, p } k =
      if k < 0 orelse k > n then 0.0
      else if n <= 500 then
        choose (n, k) * Math.pow (p, real k)
        * Math.pow (1.0 - p, real (n - k))
      else if p <= 0.0 then (if k = 0 then 1.0 else 0.0)
      else if p >= 1.0 then (if k = n then 1.0 else 0.0)
      else
        let
          val rn = real n
          val rk = real k
        in
          Math.exp (Specfun.lgamma (rn + 1.0) - Specfun.lgamma (rk + 1.0)
                    - Specfun.lgamma (rn - rk + 1.0)
                    + rk * Math.ln p + (rn - rk) * Math.ln (1.0 - p))
        end

    fun pdf par k = (check par; mass par k)

    fun cdf (par as { n, p }) k =
      ( check par
      ; if k < 0 then 0.0
        else if k >= n then 1.0
        else cumulative (mass par, real n * p) k )

    fun sample (par as { n, p }) s =
      let
        val () = check par
        fun loop (0, acc, s) = (acc, s)
          | loop (i, acc, s) =
              let val (u, s') = R.real01 s
              in loop (i - 1, if u < p then acc + 1 else acc, s') end
      in
        loop (n, 0, s)
      end
  end

  structure Poisson =
  struct
    type param = { lambda : real }

    fun check { lambda } =
      require (lambda > 0.0 andalso Real.isFinite lambda,
               "Poisson: lambda must be > 0 and finite")

    fun mass { lambda } k =
      if k < 0 then 0.0
      else Math.exp (~lambda + real k * Math.ln lambda
                     - Specfun.lgamma (real k + 1.0))

    fun pdf par k = (check par; mass par k)

    fun cdf (par as { lambda }) k =
      ( check par
      ; if k < 0 then 0.0 else cumulative (mass par, lambda) k )

    (* Knuth's multiplicative algorithm.  Needs exp (~lambda) > 0, and takes
       about lambda uniforms. *)
    fun sampleProduct lambda s =
      let
        val lcap = Math.exp (~lambda)
        fun loop (k, p, s) =
          let
            val (u, s') = R.real01 s
            val p' = p * u
          in
            if p' <= lcap then (k, s') else loop (k + 1, p', s')
          end
      in
        loop (0, 1.0, s)
      end

    (* Transformed rejection, algorithm PTRS of W. Hormann, "The transformed
       rejection method for generating Poisson random variables" (1993), for
       lambda >= 10.  The candidate stays a real until it is accepted: it is
       infinite when us = 0. *)
    fun samplePTRS lambda s =
      let
        val b = 0.931 + 2.53 * Math.sqrt lambda
        val a = ~0.059 + 0.02483 * b
        val invAlpha = 1.1239 + 1.1328 / (b - 3.4)
        val vr = 0.9277 - 3.6224 / (b - 2.0)
        val lnLambda = Math.ln lambda
        fun loop s =
          let
            val (u0, s1) = R.real01 s
            val (v, s2) = R.real01 s1
            val u = u0 - 0.5
            val us = 0.5 - Real.abs u
            val k = Real.realFloor ((2.0 * a / us + b) * u + lambda + 0.43)
            fun accept () =
              Math.ln v + Math.ln invAlpha - Math.ln (a / (us * us) + b)
              <= ~lambda + k * lnLambda - Specfun.lgamma (k + 1.0)
          in
            if us >= 0.07 andalso v <= vr then (Real.floor k, s2)
            else if k < 0.0 orelse (us < 0.013 andalso v > us) then loop s2
            else if accept () then (Real.floor k, s2)
            else loop s2
          end
      in
        loop s
      end

    (* The product method keeps the draws of a given seed as they were; past
       about 745 its exp (~lambda) is 0 and the draws no longer depend on
       lambda.  The upper limit is ten standard deviations short of 2^31, so
       that a draw fits MLton's 32-bit int. *)
    fun sample (par as { lambda }) s =
      ( check par
      ; require (lambda <= 2.147E9, "Poisson.sample: lambda must be <= 2.147E9")
      ; if lambda < 500.0 then sampleProduct lambda s else samplePTRS lambda s )
  end

  (* ---- ordinary least-squares regression ---- *)

  fun linregress pts =
    let
      val n = real (List.length pts)
      val () = if n < 2.0 then raise Empty else ()
      val (sx, sy) =
        List.foldl (fn ((x, y), (ax, ay)) => (ax + x, ay + y)) (0.0, 0.0) pts
      val mx = sx / n
      val my = sy / n
      val (sxx, syy, sxy) =
        List.foldl
          (fn ((x, y), (axx, ayy, axy)) =>
             let val dx = x - mx val dy = y - my
             in (axx + dx * dx, ayy + dy * dy, axy + dx * dy) end)
          (0.0, 0.0, 0.0) pts
      val () = if sxx <= 0.0 orelse isConstant (List.map #1 pts)
               then raise Empty else ()
      val slope = sxy / sxx
      val intercept = my - slope * mx
      val r2 = if syy <= 0.0 orelse isConstant (List.map #2 pts) then 1.0 else (sxy * sxy) / (sxx * syy)
    in
      { slope = slope, intercept = intercept, r2 = r2 }
    end

  (* ---- correlation ---- *)

  (* Pearson r = Sum dx*dy / sqrt(Sum dx^2 * Sum dy^2), where dx = x - mean x
     and dy = y - mean y. *)
  fun pearson (xs, ys) =
    let
      val n = List.length xs
      val () = if n <> List.length ys orelse n < 2 then raise Empty else ()
      val mx = mean xs
      val my = mean ys
      val (sxy, sxx, syy) =
        ListPair.foldl
          (fn (x, y, (axy, axx, ayy)) =>
             let val dx = x - mx val dy = y - my
             in (axy + dx * dy, axx + dx * dx, ayy + dy * dy) end)
          (0.0, 0.0, 0.0) (xs, ys)
      val () = if sxx <= 0.0 orelse syy <= 0.0
                  orelse isConstant xs orelse isConstant ys
               then raise Empty else ()
    in
      sxy / Math.sqrt (sxx * syy)
    end

  val correlation = pearson

  (* Average (fractional) ranks: an element with L strictly-smaller and E equal
     values (E counts itself) occupies positions L+1..L+E, whose mean is
     L + (E+1)/2.  O(n^2) but deterministic and order-independent. *)
  fun averageRanks xs =
    List.map
      (fn x =>
         let
           val less =
             List.foldl (fn (y, a) => if y < x then a + 1 else a) 0 xs
           val equal =
             List.foldl (fn (y, a) => if Real.== (y, x) then a + 1 else a) 0 xs
         in
           real less + real (equal + 1) / 2.0
         end)
      xs

  (* Spearman rho = Pearson r on the average ranks of each sample. *)
  fun spearman (xs, ys) =
    ( if List.length xs <> List.length ys then raise Empty else ()
    ; pearson (averageRanks xs, averageRanks ys) )

  (* ---- chi-square goodness-of-fit ---- *)

  (* statistic = Sum (o-e)^2/e; df = k-1; p = Q(df/2, statistic/2). *)
  fun chiSquareTest (observed, expected) =
    let
      val k = List.length observed
      val () = if k <> List.length expected orelse k < 2 then raise Empty else ()
      val () = require (List.all (fn e => e > 0.0) expected,
                        "chiSquareTest: expected counts must be > 0")
      val statistic =
        ListPair.foldl
          (fn (ob, ex, acc) => acc + (ob - ex) * (ob - ex) / ex)
          0.0 (observed, expected)
      val df = k - 1
    in
      { statistic = statistic,
        df = df,
        pValue = Specfun.gammaIncQ (real df / 2.0, statistic / 2.0) }
    end

  (* ---- F distribution ---- *)

  (* Survival P(F > x).  The F cdf is I_{u}(d1/2, d2/2) with
     u = d1 x / (d1 x + d2); using I_u(a,b) = 1 - I_{1-u}(b,a) the upper tail
     is I_{d2/(d2 + d1 x)}(d2/2, d1/2). *)
  fun fSf (x, dfn, dfd) =
    if dfn < 1 orelse dfd < 1
    then raise BadParam "fSf: degrees of freedom must be >= 1"
    else if x <= 0.0 then 1.0
    else
      let
        val d1 = real dfn
        val d2 = real dfd
      in
        Specfun.betaInc (d2 / 2.0, d1 / 2.0, d2 / (d2 + d1 * x))
      end

  (* Two-sample variance-ratio F-test, statistic = var a / var b. *)
  fun fTest (a, b) =
    let
      val na = List.length a
      val nb = List.length b
      val () = if na < 2 orelse nb < 2 then raise Empty else ()
      val va = variance a
      val vb = variance b
      val () = if vb <= 0.0 orelse isConstant b then raise Empty else ()
      val statistic = va / vb
      val dfn = na - 1
      val dfd = nb - 1
    in
      { statistic = statistic,
        dfn = dfn,
        dfd = dfd,
        pValue = fSf (statistic, dfn, dfd) }
    end

  (* ---- Student's t ---- *)

  (* Two-tailed mass P(|T| >= |t|), by the incomplete beta:
       I_x(df/2, 1/2)  with  x = df/(df+t^2),   or
       1 - I_y(1/2, df/2)  with  y = t^2/(df+t^2) = 1 - x.
     For large df, x rounds to a number next to 1 and only y holds the digits
     of t: the first form has a relative error of about df/2 roundings, the
     second one of 1/tail, so take the better one.  From df = 1E15 on the
     distribution is the normal one to within about t^4/(4 df). *)
  fun twoTailedP (t, df) =
    let val t2 = t * t
    in
      if df >= 1E15 then Specfun.erfc (Real.abs t / Math.sqrt 2.0)
      else if Real.== (t2, Real.posInf) then 0.0
      else
        let val inner = Specfun.betaInc (0.5, df / 2.0, t2 / (df + t2))
        in
          if (1.0 - inner) * df > 1.0 then 1.0 - inner
          else Specfun.betaInc (df / 2.0, 0.5, df / (df + t2))
        end
    end

  (* cdf(t) = 1 - tail/2 for t > 0, and tail/2 for t <= 0. *)
  fun studentTCdf { t, df } =
    let
      val () = require (df > 0.0, "studentTCdf: df must be > 0")
      val tail = twoTailedP (t, df)
    in
      if t > 0.0 then 1.0 - 0.5 * tail else 0.5 * tail
    end

  fun tTestOne { data, mu0 } =
    let
      val n = real (List.length data)
      val () = if n < 2.0 orelse isConstant data then raise Empty else ()
      val m = mean data
      val se = stddev data / Math.sqrt n
      val t = (m - mu0) / se
      val df = n - 1.0
    in
      { t = t, df = df, pValue = twoTailedP (t, df) }
    end

  fun tTestTwo { a, b } =
    let
      val n1 = real (List.length a)
      val n2 = real (List.length b)
      val () = if n1 < 2.0 orelse n2 < 2.0
                  orelse (isConstant a andalso isConstant b)
               then raise Empty else ()
      val m1 = mean a
      val m2 = mean b
      val v1 = variance a
      val v2 = variance b
      val df = n1 + n2 - 2.0
      val sp2 = ((n1 - 1.0) * v1 + (n2 - 1.0) * v2) / df
      val se = Math.sqrt (sp2 * (1.0 / n1 + 1.0 / n2))
      val t = (m1 - m2) / se
    in
      { t = t, df = df, pValue = twoTailedP (t, df) }
    end
end

(* Default instantiation: deterministic SplitMix64 sampling. *)
structure Stats = StatsFn (SplitMix64)
