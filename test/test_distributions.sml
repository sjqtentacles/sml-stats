(* test_distributions.sml -- pdf/cdf against published closed-form values,
   plus deterministic checks on the samplers.

   Reference values:
     N(0,1): pdf(0) = 1/sqrt(2*pi) = 0.39894228..., cdf(0) = 0.5,
             cdf(1) = 0.84134475, cdf(1.96) = 0.97500210, cdf(-1) = 0.15865525
     Binom(10,0.5): pdf(5) = 252/1024 = 0.24609375, pdf(0) = 1/1024
     Poisson(3): pdf(0) = e^-3 = 0.04978707, pdf(1) = 3*e^-3 *)

structure DistributionTests =
struct
  open Support
  structure S = Stats

  val std : S.Normal.param = { mu = 0.0, sigma = 1.0 }
  val invSqrt2pi = 1.0 / Math.sqrt (2.0 * Math.pi)

  (* tolerance for the normal cdf checks against 10-digit values *)
  val erfTol = 1E~6

  fun run () =
    let
      val () = Harness.section "Normal pdf"
      val () = checkApprox "N(0,1) pdf(0) = 1/sqrt(2pi)"
                 (invSqrt2pi, S.Normal.pdf std 0.0)
      val () = checkApprox "N(0,1) pdf symmetric"
                 (S.Normal.pdf std 1.3, S.Normal.pdf std (~1.3))
      val () = checkApprox "N(2,3) pdf(2) = 1/(3 sqrt(2pi))"
                 (invSqrt2pi / 3.0, S.Normal.pdf { mu = 2.0, sigma = 3.0 } 2.0)

      val () = Harness.section "Normal cdf"
      val () = checkApproxTol erfTol "N(0,1) cdf(0) = 0.5"
                 (0.5, S.Normal.cdf std 0.0)
      val () = checkApproxTol erfTol "N(0,1) cdf(1) = 0.8413447"
                 (0.8413447460, S.Normal.cdf std 1.0)
      val () = checkApproxTol erfTol "N(0,1) cdf(1.96) = 0.9750021"
                 (0.9750021048, S.Normal.cdf std 1.96)
      val () = checkApproxTol erfTol "N(0,1) cdf(-1) = 0.1586553"
                 (0.1586552539, S.Normal.cdf std (~1.0))
      val () = checkApproxTol erfTol "N cdf symmetry: F(x)+F(-x)=1"
                 (1.0, S.Normal.cdf std 0.7 + S.Normal.cdf std (~0.7))

      (* reference values: mpmath at 40 digits *)
      val () = Harness.section "Normal cdf: relative accuracy, also in the tail"
      val () = List.app
        (fn (x, want) =>
           checkRel 1E~12 ("cdf(" ^ Real.fmt (StringCvt.FIX (SOME 1)) x ^ ")")
             (want, S.Normal.cdf std x))
        [(~37.0, 5.7255712225245768E~300),
         (~30.0, 4.9067139271481871E~198),
         (~20.0, 2.7536241186062337E~89),
         (~15.0, 3.6709661993127509E~51),
         (~12.0, 1.776482112077679E~33),
         (~9.0, 1.1285884059538406E~19),
         (~8.0, 6.2209605742717841E~16),
         (~7.0, 1.279812543885835E~12),
         (~6.0, 9.8658764503769814E~10),
         (~5.0, 2.8665157187919391E~7),
         (~4.0, 3.1671241833119921E~5),
         (~3.0, 0.0013498980316300945),
         (~2.0, 0.022750131948179207),
         (~1.0, 0.15865525393145705),
         (~0.5, 0.3085375387259869),
         (0.0, 0.5),
         (0.5, 0.6914624612740131),
         (1.0, 0.84134474606854295),
         (2.0, 0.97724986805182079),
         (8.0, 0.99999999999999938)]
      val () = checkRel 1E~12 "N(2,3) cdf(-25)" (1.1285884059538406E~19, S.Normal.cdf { mu = 2.0, sigma = 3.0 } ~25.0)
      val () = checkApprox "cdf(-inf) = 0" (0.0, S.Normal.cdf std Real.negInf)
      val () = checkApprox "cdf(inf) = 1" (1.0, S.Normal.cdf std Real.posInf)

      val () = Harness.section "Binomial pdf/cdf"
      val b10 : S.Binomial.param = { n = 10, p = 0.5 }
      val () = checkApprox "Binom(10,.5) pdf(5) = 252/1024"
                 (252.0 / 1024.0, S.Binomial.pdf b10 5)
      val () = checkApprox "Binom(10,.5) pdf(0) = 1/1024"
                 (1.0 / 1024.0, S.Binomial.pdf b10 0)
      val () = checkApprox "Binom(10,.5) pdf(10) = 1/1024"
                 (1.0 / 1024.0, S.Binomial.pdf b10 10)
      val () = checkApprox "Binom pdf(k<0) = 0" (0.0, S.Binomial.pdf b10 (~1))
      val () = checkApprox "Binom pdf(k>n) = 0" (0.0, S.Binomial.pdf b10 11)
      val () = checkApprox "Binom(10,.5) cdf(10) = 1" (1.0, S.Binomial.cdf b10 10)
      val () = checkApprox "Binom(10,.5) cdf(4) = 0.376953125"
                 (386.0 / 1024.0, S.Binomial.cdf b10 4)
      (* sum_{k=0}^{n} pdf(k) = 1 *)
      val () =
        let
          val total =
            List.foldl (fn (k, acc) => acc + S.Binomial.pdf b10 k) 0.0
              (List.tabulate (11, fn i => i))
        in checkApprox "Binom pdf sums to 1" (1.0, total) end

      val () = Harness.section "Poisson pdf/cdf"
      val p3 : S.Poisson.param = { lambda = 3.0 }
      val em3 = Math.exp (~3.0)
      val () = checkApprox "Poisson(3) pdf(0) = e^-3" (em3, S.Poisson.pdf p3 0)
      val () = checkApprox "Poisson(3) pdf(1) = 3 e^-3"
                 (3.0 * em3, S.Poisson.pdf p3 1)
      val () = checkApprox "Poisson(3) pdf(2) = 4.5 e^-3"
                 (4.5 * em3, S.Poisson.pdf p3 2)
      val () = checkApprox "Poisson pdf(k<0) = 0" (0.0, S.Poisson.pdf p3 (~1))
      val () = checkApprox "Poisson(3) cdf(0) = e^-3" (em3, S.Poisson.cdf p3 0)
      (* tail sum approaches 1 *)
      val () = checkApproxTol 1E~6 "Poisson cdf(40) ~ 1" (1.0, S.Poisson.cdf p3 40)

      val () = Harness.section "samplers: determinism + range"
      (* same seed -> same draw *)
      val () =
        let
          val (z1, _) = S.Normal.sample std (seeded 0w1)
          val (z2, _) = S.Normal.sample std (seeded 0w1)
        in checkApprox "Normal sample reproducible" (z1, z2) end
      val () =
        let
          val (k1, _) = S.Binomial.sample b10 (seeded 0w7)
          val (k2, _) = S.Binomial.sample b10 (seeded 0w7)
        in Harness.checkInt "Binomial sample reproducible" (k1, k2) end
      (* binomial draws are within [0, n] *)
      val () =
        let
          fun draws (0, _, acc) = acc
            | draws (m, s, acc) =
                let val (k, s') = S.Binomial.sample b10 s
                in draws (m - 1, s', (k >= 0 andalso k <= 10) andalso acc) end
        in Harness.check "Binomial draws in [0,10]" (draws (200, seeded 0w3, true)) end
      (* poisson draws are non-negative *)
      val () =
        let
          fun draws (0, _, acc) = acc
            | draws (m, s, acc) =
                let val (k, s') = S.Poisson.sample p3 s
                in draws (m - 1, s', (k >= 0) andalso acc) end
        in Harness.check "Poisson draws >= 0" (draws (200, seeded 0w9, true)) end

      val () = Harness.section "samplers: law of large numbers"
      (* mean of many N(5,2) draws is close to 5 *)
      val () =
        let
          val nDraws = 20000
          fun loop (0, _, acc) = acc
            | loop (m, s, acc) =
                let val (z, s') = S.Normal.sample { mu = 5.0, sigma = 2.0 } s
                in loop (m - 1, s', acc + z) end
          val avg = loop (nDraws, seeded 0w12345, 0.0) / real nDraws
        in checkApproxTol 0.05 "Normal sample mean ~ 5" (5.0, avg) end
      (* mean of many Binom(10,0.3) draws is close to n*p = 3 *)
      val () =
        let
          val nDraws = 20000
          val par : S.Binomial.param = { n = 10, p = 0.3 }
          fun loop (0, _, acc) = acc
            | loop (m, s, acc) =
                let val (k, s') = S.Binomial.sample par s
                in loop (m - 1, s', acc + real k) end
          val avg = loop (nDraws, seeded 0w555, 0.0) / real nDraws
        in checkApproxTol 0.05 "Binomial sample mean ~ n*p = 3" (3.0, avg) end
      (* mean of many Poisson(4) draws is close to lambda = 4 *)
      val () =
        let
          val nDraws = 20000
          fun loop (0, _, acc) = acc
            | loop (m, s, acc) =
                let val (k, s') = S.Poisson.sample { lambda = 4.0 } s
                in loop (m - 1, s', acc + real k) end
          val avg = loop (nDraws, seeded 0w8888, 0.0) / real nDraws
        in checkApproxTol 0.06 "Poisson sample mean ~ lambda = 4" (4.0, avg) end

      (* reference values: exact log-gamma sums in mpmath at 40 digits *)
      val () = Harness.section "Binomial: large n"
      val b2000 : S.Binomial.param = { n = 2000, p = 0.5 }
      val () = checkRel 1E~9 "n = 1000, pdf(500)"
                 (0.0252250181783608, S.Binomial.pdf { n = 1000, p = 0.5 } 500)
      val () = checkRel 1E~9 "n = 1000, cdf(480)"
                 (0.1087241466020705, S.Binomial.cdf { n = 1000, p = 0.5 } 480)
      val () = checkRel 1E~9 "n = 2000, pdf(1000)"
                 (0.01783901114585432, S.Binomial.pdf b2000 1000)
      val () = checkRel 1E~9 "n = 2000, cdf(1000)"
                 (0.5089195055729272, S.Binomial.cdf b2000 1000)
      val () = checkRel 1E~9 "n = 2000, cdf(1050)"
                 (0.9880525473354766, S.Binomial.cdf b2000 1050)
      val () = checkRel 1E~9 "n = 2000, p = 0.1, pdf(150)"
                 (1.806334659509479E~5, S.Binomial.pdf { n = 2000, p = 0.1 } 150)
      val () = checkRel 1E~9 "n = 2000, p = 0.1, cdf(150)"
                 (6.377916599140862E~5, S.Binomial.cdf { n = 2000, p = 0.1 } 150)
      val () = checkRel 1E~7 "n = 1e6, pdf(500000)"
                 (7.978843613317501E~4, S.Binomial.pdf { n = 1000000, p = 0.5 } 500000)
      val () = checkRel 1E~7 "n = 1e6, cdf(499000)"
                 (0.02280414993269104, S.Binomial.cdf { n = 1000000, p = 0.5 } 499000)
      (* the two ways of computing the pdf meet at n = 500:
         P_501(k) = p P_500(k-1) + (1-p) P_500(k) *)
      val () = checkRel 1E~10 "n = 501 follows from n = 500"
                 (0.3 * S.Binomial.pdf { n = 500, p = 0.3 } 149
                  + 0.7 * S.Binomial.pdf { n = 500, p = 0.3 } 150,
                  S.Binomial.pdf { n = 501, p = 0.3 } 150)
      val () = List.app
        (fn n =>
           let val nm = "n = " ^ Int.toString n
           in checkApprox (nm ^ ", p = 0: pdf(0)") (1.0, S.Binomial.pdf { n = n, p = 0.0 } 0);
              checkApprox (nm ^ ", p = 0: pdf(1)") (0.0, S.Binomial.pdf { n = n, p = 0.0 } 1);
              checkApprox (nm ^ ", p = 0: cdf(0)") (1.0, S.Binomial.cdf { n = n, p = 0.0 } 0);
              checkApprox (nm ^ ", p = 1: pdf(n)") (1.0, S.Binomial.pdf { n = n, p = 1.0 } n);
              checkApprox (nm ^ ", p = 1: cdf(n-1)")
                (0.0, S.Binomial.cdf { n = n, p = 1.0 } (n - 1))
           end) [10, 2000]

      val () = Harness.section "cdf stays within [0,1] and increases"
      fun proper cdf top =
        let fun go (k, prev) =
              k > top orelse
              let val c = cdf k in prev <= c andalso c <= 1.0 andalso go (k + 1, c) end
        in go (0, 0.0) end
      val () = Harness.check "Binom(50,.1)" (proper (S.Binomial.cdf { n = 50, p = 0.1 }) 50)
      val () = Harness.check "Poisson(50)" (proper (S.Poisson.cdf { lambda = 50.0 }) 400)
      val () = checkRel 1E~9 "Poisson(50) cdf(60)"
                 (0.9278398201867431, S.Poisson.cdf { lambda = 50.0 } 60)
      val () = checkRel 1E~9 "Poisson(50) cdf(20)"
                 (1.235187221871002E~6, S.Poisson.cdf { lambda = 50.0 } 20)
      val () = checkRel 1E~7 "Poisson(1e5) cdf(100000)"
                 (0.5008410430993401, S.Poisson.cdf { lambda = 1E5 } 100000)

      val () = Harness.section "Poisson sampler: mean and variance within 4 standard errors"
      val () = List.app
        (fn (name, lambda) =>
           let
             val nDraws = 4000
             fun loop (0, _, s1, s2) = (s1 / real nDraws, s2 / real nDraws)
               | loop (m, s, s1, s2) =
                   let
                     val (k, s') = S.Poisson.sample { lambda = lambda } s
                     val d = real k - lambda
                   in loop (m - 1, s', s1 + d, s2 + d * d) end
             val (bias, spread) = loop (nDraws, seeded 0w42, 0.0, 0.0)
             val n = real nDraws
           in
             Harness.check ("mean, lambda = " ^ name)
               (Real.abs bias <= 4.0 * Math.sqrt (lambda / n));
             Harness.check ("variance, lambda = " ^ name)
               (Real.abs (spread / lambda - 1.0)
                <= 4.0 * Math.sqrt ((2.0 + 1.0 / lambda) / n))
           end)
        [("0.5", 0.5), ("10", 10.0), ("499", 499.0), ("500", 500.0),
         ("1000", 1000.0), ("1e6", 1E6)]

      val () = Harness.section "parameters outside the domain"
      val s0 = seeded 0w1
      val () = List.app
        (fn (name, sigma) =>
           let val par = { mu = 0.0, sigma = sigma }
           in checkBadParam ("Normal pdf, sigma = " ^ name) (fn () => S.Normal.pdf par 0.0);
              checkBadParam ("Normal cdf, sigma = " ^ name) (fn () => S.Normal.cdf par 0.0);
              checkBadParam ("Normal sample, sigma = " ^ name) (fn () => S.Normal.sample par s0)
           end) [("0", 0.0), ("-1", ~1.0), ("nan", nan)]
      val () = List.app
        (fn (name, mu) =>
           let val par = { mu = mu, sigma = 1.0 }
           in checkBadParam ("Normal pdf, mu = " ^ name) (fn () => S.Normal.pdf par 0.0);
              checkBadParam ("Normal cdf, mu = " ^ name) (fn () => S.Normal.cdf par 0.0);
              checkBadParam ("Normal sample, mu = " ^ name) (fn () => S.Normal.sample par s0)
           end) [("nan", nan), ("inf", Real.posInf)]
      val () = List.app
        (fn (name, par) =>
           ( checkBadParam ("Binomial pdf, " ^ name) (fn () => S.Binomial.pdf par 0)
           ; checkBadParam ("Binomial cdf, " ^ name) (fn () => S.Binomial.cdf par 0) ))
        [("n = -1", { n = ~1, p = 0.5 }), ("p = -0.1", { n = 5, p = ~0.1 }),
         ("p = 1.1", { n = 5, p = 1.1 }), ("p = nan", { n = 5, p = nan })]
      val () = List.app
        (fn (name, lambda) =>
           ( checkBadParam ("Poisson pdf, lambda = " ^ name)
               (fn () => S.Poisson.pdf { lambda = lambda } 0)
           ; checkBadParam ("Poisson cdf, lambda = " ^ name)
               (fn () => S.Poisson.cdf { lambda = lambda } 0) ))
        [("0", 0.0), ("-1", ~1.0), ("nan", nan), ("inf", Real.posInf)]
      val () = Harness.checkInt "Binomial sample, n = 0"
                 (0, #1 (S.Binomial.sample { n = 0, p = 0.5 } s0))
      val () = checkBadParam "Binomial sample, p = 1.1"
                 (fn () => S.Binomial.sample { n = 5, p = 1.1 } s0)
      (* a draw near 2^31 raised Overflow on MLton only *)
      val () = Harness.check "Poisson sample, lambda = 2.147e9"
                 (Real.abs (real (#1 (S.Poisson.sample { lambda = 2.147E9 } s0)) - 2.147E9)
                  <= 10.0 * Math.sqrt 2.147E9)
      val () = List.app
        (fn (name, lambda) =>
           checkBadParam ("Poisson sample, lambda = " ^ name)
             (fn () => S.Poisson.sample { lambda = lambda } s0))
        [("2147483648", 2147483648.0), ("1e10", 1E10)]
      (* 0.5398278372760267 from mpmath's betainc at 40 digits; an incomplete
         beta that loses digits for large shapes gave 0.53982752 *)
      val () = Harness.check "studentTCdf at t = 0.1, df = 1e10"
                 (Real.abs (S.studentTCdf { t = 0.1, df = 1E10 } - 0.5398278372760267)
                  <= 1E~12)
      (* last: without the checks these two never return *)
      val () = checkBadParam "Binomial sample, n = -1"
                 (fn () => S.Binomial.sample { n = ~1, p = 0.5 } s0)
      val () = checkBadParam "Poisson sample, lambda = nan"
                 (fn () => S.Poisson.sample { lambda = nan } s0)
    in
      ()
    end
end
