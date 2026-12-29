(* test_ttest.sml -- Student-t CDF and t-tests against published values.

   studentTCdf vectors:
     cdf(t=0,  df=5)  = 0.5            (symmetry)
     cdf(t=1,  df=1)  = 0.75           (Cauchy: 0.5 + atan(1)/pi)
     cdf(t=-1, df=1)  = 0.25
   t-table vectors:
     df=10, |t|=2.228 -> two-tailed p ~ 0.05
   Two-sample pooled (clean by construction):
     a=[1..5], b=[6..10]: m1=3, m2=8, v1=v2=2.5, sp2=2.5,
     se = sqrt(2.5*(2/5)) = 1, t = (3-8)/1 = -5, df = 8. *)

structure TTestTests =
struct
  open Support
  structure S = Stats

  val tTol = 1E~5

  fun run () =
    let
      val () = Harness.section "studentTCdf closed forms"
      val () = checkApproxTol tTol "cdf(0, df=5) = 0.5"
                 (0.5, S.studentTCdf { t = 0.0, df = 5.0 })
      val () = checkApproxTol tTol "cdf(1, df=1) = 0.75 (Cauchy)"
                 (0.75, S.studentTCdf { t = 1.0, df = 1.0 })
      val () = checkApproxTol tTol "cdf(-1, df=1) = 0.25"
                 (0.25, S.studentTCdf { t = ~1.0, df = 1.0 })
      (* Cauchy closed form at several points: F(t) = 0.5 + atan(t)/pi *)
      val () = checkApproxTol tTol "cdf(2, df=1) = 0.5+atan2/pi"
                 (0.5 + Math.atan 2.0 / Math.pi,
                  S.studentTCdf { t = 2.0, df = 1.0 })
      (* monotone, in (0,1) *)
      val () = Harness.check "cdf increasing in t"
                 (S.studentTCdf { t = 1.0, df = 8.0 }
                  < S.studentTCdf { t = 2.0, df = 8.0 })

      (* reference values: mpmath at 40 digits *)
      val () = Harness.section "studentTCdf accuracy"
      val () = checkRel 1E~11 "t = -1, df = 2" (0.21132486540518712, S.studentTCdf { t = ~1.0, df = 2.0 })
      val () = checkRel 1E~11 "t = -3, df = 10" (0.0066718275112847886, S.studentTCdf { t = ~3.0, df = 10.0 })
      val () = checkRel 1E~11 "t = -40, df = 30" (6.8630225972032014E~28, S.studentTCdf { t = ~40.0, df = 30.0 })
      val () = checkRel 1E~11 "t = -8, df = 50" (8.3164830141606918E~11, S.studentTCdf { t = ~8.0, df = 50.0 })
      val () = checkRel 1E~11 "t = 1.5, df = 4" (0.896, S.studentTCdf { t = 1.5, df = 4.0 })
      val () = checkRel 1E~11 "t = -0.01, df = 100" (0.49602060511721425, S.studentTCdf { t = ~0.01, df = 100.0 })
      val () = checkRel 1E~11 "t = -2.5, df = 0.5" (0.20048526452664659, S.studentTCdf { t = ~2.5, df = 0.5 })
      (* df/(df+t^2) rounds to 1 here; the value is the normal cdf's *)
      val () = checkApproxTol 1E~5 "t = 0.001, df = 1e12"
                 (0.50039894221391106, S.studentTCdf { t = 0.001, df = 1E12 })
      val () = checkRel 1E~12 "t = -1, df = inf is the normal cdf"
                 (0.15865525393145705, S.studentTCdf { t = ~1.0, df = Real.posInf })
      val () = checkRel 1E~12 "t = -5, df = 1e20 is the normal cdf"
                 (2.8665157187919391E~7, S.studentTCdf { t = ~5.0, df = 1E20 })
      val () = checkApprox "t = 1e200" (1.0, S.studentTCdf { t = 1E200, df = 3.0 })
      val () = checkApprox "t = -1e200" (0.0, S.studentTCdf { t = ~1E200, df = 3.0 })

      val () = Harness.section "one-sample t-test"
      (* data = [1..5], mu0 = 3 = mean -> t = 0, p = 1 *)
      val r0 = S.tTestOne { data = [1.0,2.0,3.0,4.0,5.0], mu0 = 3.0 }
      val () = checkApproxTol tTol "t = 0 when mu0 = mean" (0.0, #t r0)
      val () = checkApproxTol tTol "df = n-1 = 4" (4.0, #df r0)
      val () = checkApproxTol tTol "p = 1 when t = 0" (1.0, #pValue r0)
      (* data = [1..5], mu0 = 0: mean 3, s = sqrt 2.5, se = s/sqrt 5,
         t = 3 / (sqrt2.5/sqrt5) = 3 / sqrt(0.5) = 4.2426407 *)
      val r1 = S.tTestOne { data = [1.0,2.0,3.0,4.0,5.0], mu0 = 0.0 }
      val () = checkApproxTol tTol "one-sample t = 4.2426407"
                 (3.0 / Math.sqrt 0.5, #t r1)
      val () = Harness.check "one-sample p < 0.05" (#pValue r1 < 0.05)

      val () = Harness.section "t-table p-value (df=10, t=2.228)"
      (* critical t for two-tailed alpha=0.05, df=10 is 2.228; p ~ 0.05 *)
      val () = checkApproxTol 1E~3 "p(|t|=2.228, df=10) ~ 0.05"
                 (0.05, S.studentTCdf { t = ~2.228, df = 10.0 } * 2.0)

      val () = Harness.section "two-sample pooled t-test"
      val r2 = S.tTestTwo { a = [1.0,2.0,3.0,4.0,5.0],
                            b = [6.0,7.0,8.0,9.0,10.0] }
      val () = checkApproxTol tTol "two-sample t = -5" (~5.0, #t r2)
      val () = checkApproxTol tTol "two-sample df = 8" (8.0, #df r2)
      (* t=-5, df=8 -> two-tailed p ~ 0.00105 *)
      val () = Harness.check "two-sample p very small" (#pValue r2 < 0.002)
      val () = checkApproxTol 1E~4 "two-sample p ~ 0.00105"
                 (0.00105, #pValue r2)
      (* identical samples -> t = 0, p = 1 *)
      val r3 = S.tTestTwo { a = [1.0,2.0,3.0,4.0,5.0],
                            b = [1.0,2.0,3.0,4.0,5.0] }
      val () = checkApproxTol tTol "identical samples t = 0" (0.0, #t r3)
      val () = checkApproxTol tTol "identical samples p = 1" (1.0, #pValue r3)

      val () = Harness.section "t-tests: constant data"
      val () = List.app
        (fn (name, xs) =>
           ( checkEmpty ("one-sample, mu0 = mean, " ^ name)
               (fn () => S.tTestOne { data = xs, mu0 = hd xs })
           ; checkEmpty ("one-sample, mu0 <> mean, " ^ name)
               (fn () => S.tTestOne { data = xs, mu0 = 5.0 })
           ; checkEmpty ("two-sample, same constant, " ^ name)
               (fn () => S.tTestTwo { a = xs, b = xs })
           ; checkEmpty ("two-sample, different constants, " ^ name)
               (fn () => S.tTestTwo { a = xs, b = [5.0, 5.0] }) ))
        (("2.0 x 3", [2.0, 2.0, 2.0]) :: constants)
      (* one constant sample still leaves a pooled variance:
         m = 2, 5; sp2 = (0 + 2)/4; se = sqrt (0.5 * 2/3); t = -3/se *)
      val () = checkApproxTol tTol "one constant sample is fine"
                 (~3.0 / Math.sqrt (1.0 / 3.0),
                  #t (S.tTestTwo { a = [2.0,2.0,2.0], b = [4.0,5.0,6.0] }))

      val () = Harness.section "studentTCdf parameters"
      val () = checkBadParam "df = 0" (fn () => S.studentTCdf { t = 1.0, df = 0.0 })
      val () = checkBadParam "df = nan" (fn () => S.studentTCdf { t = 1.0, df = nan })
    in
      ()
    end
end
