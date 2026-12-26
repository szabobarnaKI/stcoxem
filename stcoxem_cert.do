* stcoxem_cert.do -- certification script for stcoxem 1.2.1
* 1.0.1: c12-c20, the items of revision_backlog.md (B numbers); SUMMARY block
* rev 55: Aitken probe removed from c0; c11 asserts that accelerate(aitken),
*   squarem and none converge to the same theta on simulated and registry data.
* rev 53: simulated data without delayed entry by default (stcox refuses
*   shared() with delayed entry: 498); true frailty renamed utrue; c0 convergence
*   probe (informational); c6 and c10 use delayed entry with forceshared.
*
* Runs the package as a user would get it: the files are found on the ado
* path (autoload), not -run-. Simulated data (fixed seed), so the script is
* self-contained; an optional block reruns the key comparison on the user's
* registry test set if $REALDATA points to it.
*
* Before running, put in $TDIR (from claude_communication ado/stcoxem/):
*   stcoxem.ado  stcoxem_p.ado  stcoxem.sthlp  stcoxem_postestimation.sthlp
*   stcoxem.jar  stcoxem.pkg  stata.toc
*
*   c1 e() layout, version, help files present
*   c2 estimates vs stcox, shared(): b, theta, ll, ll_c, chi2_c, se_theta, V
*   c3 predict vs stcox, shared() and vs ufrailty()/generate()
*   c4 vce(robust)/vce(cluster) == stcox, offset(ln u) vce(cluster)
*   c5 options: strata, none, bootstrap, plci, noplse, nolrtest, coxiter,
*      accelerate, replay/display options, no covariates, collinearity
*   c6 integer pweights == expanded data (k copies, new group ids)
*   c7 postestimation: estat, lrtest vs stcox's, margins, test, stcurve (PNG)
*   c8 error codes
*   c9 (optional) registry test set vs stcox, shared()
*   c10 delayed entry: 498 without forceshared; with it vs stcox forceshared
*   c0 (informational) EM iterations by tolerance and acceleration
*   c11 squarem, aitken, none all converge to the tight solution (B6 B7)
*   c12 B1 B2 input checks            c13 B17 B19 terms as stcox
*   c14 B18 strata without failures   c15 B14 predict's note
*   c16 B20 bootstrap                 c17 B21 theta out of range
*   c18 B22 generate()/ufrailty()     c19 B4 theta row
*   c20 B3 B5 B9 B10 B11 B12 B16
*   c21-c24 tvc(): native fits vs stcox, shared() tvc() texp() breslow
*      (b by name, theta, ll, se_theta, oim SE, xb, effects == ln ufrailty())
*      c21 default texp   c22 variable in both lists, ln(_t)
*      c23 factor variable in tvc(), step texp   c24 delayed entry
*   c25 parallel() == the bootstrap without it   c26 its rules, notes, help
*   c27 net install into a temporary PLUS folder; parallel() from that copy
*   c28 plse and plci against an independent reference (B8), e(mem_est) (B11), resamples (B23), no SE of theta when
*      the maximum is at theta = 0 (B24)

version 16
clear all
discard
set more off

* $TDIR and $REALDATA may be set by the caller (jobs/stcoxem/next.do)
if "$TDIR" == ""     global TDIR     "C:\Barna\PhD/ado development/stcoxem/most recent"
if "$REALDATA" == "" global REALDATA "$TDIR/test_set.dta"
global TIGHT    "tolerance(1e-11) maxiter(5000)"
global FAILED   ""
global C_DONE   ""
global PNGS     ""
local logf "$TDIR/stcoxem_cert.log"

capture log close tlog
log using "`logf'", text replace name(tlog)
di as txt "Stata " c(stata_version) "  " c(os) "  " c(current_date) " " c(current_time)

* ---- package from $TDIR, first on the ado path ----
* ($TDIR is taken off again at the end only if it was not there before)
local tdn = lower(subinstr("$TDIR", char(92), "/", .))
local apn = lower(subinstr(`"`c(adopath)'"', char(92), "/", .))
local had = strpos(`"`apn'"', "`tdn'") > 0
adopath ++ "$TDIR"
capture noisily which stcoxem
capture noisily which stcoxem_p

* ======================= helpers ========================================
* simulated data: 250 groups of 1-5 subjects, one record each, gamma
* frailty (theta 0.6), Weibull baseline, censoring, times rounded to 0.05
* (ties); "simdata late": 30% delayed entry
capture program drop simdata
program define simdata
    args late
    clear
    set seed 20261126
    quietly set obs 250
    gen long gid = _n
    gen double utrue = rgamma(1/0.6, 0.6)
    gen byte n = 1 + floor(runiform()*5)
    quietly expand n
    sort gid
    gen long id = _n
    gen double x1 = rnormal()
    gen byte x2 = runiform() < 0.4
    gen byte x3 = 1 + floor(3*runiform())
    gen double eta = 0.5*x1 - 0.4*x2 + 0.3*(x3==2) + 0.6*(x3==3)
    gen double t = (-ln(runiform())/(0.1*utrue*exp(eta)))^(1/1.2)
    gen double c = 12*runiform()
    gen double y = ceil(min(t, c)*20)/20
    gen byte d = t <= c
    gen double t0 = cond(runiform() < 0.3, floor(0.5*y*20)/20, 0)
    if "`late'" == "" quietly replace t0 = 0
    gen long cl = ceil(gid/10)
    gen byte w = 1 + mod(gid, 3)
    drop t c eta n
    quietly stset y, failure(d) id(id) time0(t0)
end

* check "label" condition
capture program drop check
program define check
    gettoken lbl 0 : 0
    di as txt "  `lbl'"
    assert `0'
end

* cmps a b tol "label": reldif of two scalars/expressions
capture program drop cmps
program define cmps
    args a b tol lbl
    tempname x y
    scalar `x' = `a'
    scalar `y' = `b'
    di as txt "  " %-40s "`lbl'" as res %14.0g `x' %14.0g `y' ///
        as txt "  reldif " %9.2e reldif(`x', `y')
    assert reldif(`x', `y') < `tol'
end

* cmpv a b tol "label": variables, same missing pattern, max reldif < tol
capture program drop cmpv
program define cmpv
    args a b tol lbl
    tempvar rd
    quietly count if missing(`a') != missing(`b')
    local nm = r(N)
    quietly count if !missing(`a')
    local nn = r(N)
    quietly gen double `rd' = reldif(`a', `b') if !missing(`a') & !missing(`b')
    quietly summarize `rd', meanonly
    local mx = cond(r(N) == 0, 0, r(max))
    di as txt "  " %-40s "`lbl'" " n=" %5.0f `nn' "  max reldif=" %9.2e `mx' ///
        "  missing-pattern diffs=" `nm'
    assert `nm' == 0 & `nn' > 0 & `mx' < `tol'
end

* cmpm A B tol "label": mreldif of two matrices (same stripe asserted)
capture program drop cmpm
program define cmpm
    args A B tol lbl
    local ca : colfullnames `A'
    local cb : colfullnames `B'
    di as txt "  " %-40s "`lbl'" "  mreldif " %9.2e mreldif(`A', `B')
    assert `"`ca'"' == `"`cb'"'
    assert mreldif(`A', `B') < `tol'
end

* rcis "label" #rc command
capture program drop rcis
program define rcis
    gettoken lbl 0 : 0
    gettoken want 0 : 0
    capture noisily `0'
    local got = _rc
    di as txt "  `lbl': rc = `got' (expected `want')"
    assert `got' == `want'
end

capture program drop runtest
program define runtest
    di as res _n "===== `0' ====="
    capture noisily `0'
    if _rc {
        di as err "`0' FAILED (rc = " _rc ")"
        global FAILED $FAILED `0'
    }
    else di as res "`0' passed"
    global C_DONE $C_DONE `0'
end

* ======================= tests ==========================================
* C1: version, e() layout, help files
capture program drop c1
program define c1
    findfile stcoxem.ado
    local f `"`r(fn)'"'
    mata: l_ = cat(st_local("f")); st_local("v1", l_[1])
    di as txt "  first line: `v1'"
    check "a: version 1.2.1 loaded" strpos(`"`v1'"', "version 1.2.1") > 0
    findfile stcoxem_p.ado
    findfile stcoxem.sthlp
    findfile stcoxem_postestimation.sthlp
    simdata
    stcoxem x1 x2 i.x3, shared(gid) nolog
    check "b: e(cmd) stcox_fr"      "`e(cmd)'" == "stcox_fr"
    check "c: e(cmd2) stcox"        "`e(cmd2)'" == "stcox"
    check "d: e(estimator) em"      "`e(estimator)'" == "em"
    check "e: e(predict) stcox_p"   "`e(predict)'" == "stcox_p"
    check "f: e(estat_cmd)"         "`e(estat_cmd)'" == "stcox_estat"
    check "g: e(shared) gid"        "`e(shared)'" == "gid"
    check "h: e(vce) oim (default)" "`e(vce)'" == "oim"
    check "i: e(se_theta_source)"   "`e(se_theta_source)'" == "plse"
    check "j: e(N_g) 250"           e(N_g) == 250
    check "k: converged"            e(converged) == 1
    check "l: cmdline"              substr("`e(cmdline)'", 1, 8) == "stcoxem "
    check "m: datasignature"        "`e(datasignature)'" != ""
    local cn : colfullnames e(b)
    di as txt "  stripe: `cn'"
    check "n: stripe has base level" strpos("`cn'", "1b.x3") > 0
    check "o: e(H0mean) nonmissing"  !missing(e(H0mean))
end

* C2: estimates vs stcox, shared() frailty(gamma)
capture program drop c2
program define c2
    simdata
    quietly stcox x1 x2 i.x3, shared(gid) breslow
    tempname bs Vs
    matrix `bs' = e(b)
    matrix `Vs' = e(V)
    local th = e(theta)
    local seth = e(se_theta)
    local ll = e(ll)
    local llc = e(ll_c)
    local chic = e(chi2_c)
    local Ns = e(N_sub)
    local Nf = e(N_fail)
    local rk = e(risk)
    stcoxem x1 x2 i.x3, shared(gid) nolog
    tempname be Ve
    matrix `be' = e(b)
    matrix `Ve' = e(V)
    cmpm `be' `bs' 1e-5 "a: b vs stcox"
    cmps e(theta) `th' 1e-4 "b: theta vs stcox"
    cmps e(ll) `ll' 1e-6 "c: ll vs stcox"
    cmps e(ll_c) `llc' 1e-8 "d: ll_c vs stcox"
    cmps e(chi2_c) `chic' 1e-3 "e: chi2_c vs stcox"
    cmps e(se_theta) `seth' 2e-3 "f: se_theta (plse) vs stcox"
    di as txt "  g: (info) se_theta_oim " e(se_theta_oim) "  plse " e(se_theta)
    cmps e(N_sub) `Ns' 1e-12 "h: N_sub"
    cmps e(N_fail) `Nf' 1e-12 "i: N_fail"
    cmps e(risk) `rk' 1e-12 "j: risk"
    * oim SEs of b within 10% of stcox's
    local k = colsof(`be')
    forvalues j = 1/`k' {
        if `Vs'[`j',`j'] > 0 {
            cmps sqrt(`Ve'[`j',`j']) sqrt(`Vs'[`j',`j']) 0.10 "k: SE[`j'] vs stcox (10%)"
        }
    }
end

* C3: predict -- Path A vs stcox, shared() and vs stcoxem's own variables
capture program drop c3
program define c3
    simdata
    quietly stcox x1 x2 i.x3, shared(gid) breslow
    foreach s in xb hr effects basechazard mgale csnell deviance {
        quietly predict double st_`s', `s'
    }
    quietly predict double st_mgp, mgale partial
    quietly predict double st_sc*, scores
    stcoxem x1 x2 i.x3, shared(gid) nolog $TIGHT ufrailty(u_em) generate(dh_em)
    foreach s in xb hr effects basechazard mgale csnell deviance {
        quietly predict double em_`s', `s'
    }
    quietly predict double em_mgp, mgale partial
    quietly predict double em_sc*, scores
    cmpv em_xb st_xb 1e-5 "a: xb"
    cmpv em_hr st_hr 1e-5 "b: hr"
    cmpv em_effects st_effects 1e-3 "c: effects vs stcox"
    cmpv em_basechazard st_basechazard 1e-4 "d: basechazard vs stcox"
    cmpv em_mgale st_mgale 1e-4 "e: mgale vs stcox"
    cmpv em_mgp st_mgp 1e-4 "f: mgale partial vs stcox"
    cmpv em_csnell st_csnell 1e-4 "g: csnell vs stcox"
    cmpv em_deviance st_deviance 1e-4 "h: deviance vs stcox"
    local k = colsof(e(b))
    forvalues j = 1/`k' {
        capture confirm variable em_sc`j'
        if !_rc {
            quietly count if !missing(em_sc`j')
            if r(N) > 0 cmpv em_sc`j' st_sc`j' 1e-4 "i: scores[`j'] vs stcox"
        }
    }
    gen double lnu_em = ln(u_em)
    cmpv em_effects lnu_em 1e-7 "j: effects == ln ufrailty()"
    * basechazard at _t == running sum of generate() over the distinct times
    * (single-record subjects with delayed entry: H0(_t) = H0(_t0) + dh)
    gen double h0t0 = em_basechazard - dh_em
    quietly count if _t0 == 0 & abs(h0t0) > 1e-8*(1+em_basechazard)
    check "k: basechazard == generate() when _t0==0" r(N) == 0
    check "l: e() intact after predict" "`e(cmd)'" == "stcox_fr" & "`e(estimator)'" == "em"
end

* C4: vce(robust), vce(cluster) == stcox with offset ln u and vce(cluster)
capture program drop c4
program define c4
    simdata
    stcoxem x1 x2 i.x3, shared(gid) nolog $TIGHT vce(robust) ufrailty(u) nolrtest
    tempname bR VR
    matrix `bR' = e(b)
    matrix `VR' = e(V)
    check "a: e(vcetype) Robust"   "`e(vcetype)'" == "Robust"
    check "b: e(clustvar) gid"     "`e(clustvar)'" == "gid"
    check "c: e(N_clust) 250"      e(N_clust) == 250
    capture confirm matrix e(V_modelbased)
    check "d: e(V_modelbased) posted" _rc == 0
    gen double lnu = ln(u)
    quietly stcox x1 x2 i.x3, offset(lnu) breslow vce(cluster gid)
    tempname bS VS
    matrix `bS' = e(b)
    matrix `VS' = e(V)
    cmpm `bR' `bS' 1e-7 "e: b vs offset stcox"
    cmpm `VR' `VS' 1e-6 "f: robust V vs stcox vce(cluster gid)"
    drop u lnu
    stcoxem x1 x2 i.x3, shared(gid) nolog $TIGHT vce(cluster cl) ufrailty(u) nolrtest
    matrix `VR' = e(V)
    check "g: e(N_clust) 25" e(N_clust) == 25
    gen double lnu = ln(u)
    quietly stcox x1 x2 i.x3, offset(lnu) breslow vce(cluster cl)
    matrix `VS' = e(V)
    cmpm `VR' `VS' 1e-6 "h: cluster V vs stcox vce(cluster cl)"
end

* C5: options and display
capture program drop c5
program define c5
    simdata
    rcis "a: strata(x2)" 0 stcoxem x1 i.x3, shared(gid) strata(x2) nolog
    check "   N_strata 2" e(N_strata) == 2
    rcis "b: vce(none)" 0 stcoxem x1 x2 i.x3, shared(gid) vce(none) nolog
    capture confirm matrix e(V)
    check "   no e(V)" _rc != 0
    check "   no se_theta" missing(e(se_theta))
    local thn = e(theta)
    rcis "c: vce(bootstrap)" 0 stcoxem x1 x2 i.x3, shared(gid) vce(bootstrap) reps(5) bsseed(1) nolog
    check "   vcetype Bootstrap" "`e(vcetype)'" == "Bootstrap"
    check "   N_reps <= 5" e(N_reps) <= 5 & e(N_reps) >= 2
    check "   se_theta source bootstrap" "`e(se_theta_source)'" == "bootstrap"
    cmps e(theta) `thn' 1e-12 "   theta same as vce(none)"
    rcis "d: plci" 0 stcoxem x1 x2 i.x3, shared(gid) plci nolog
    check "   lower < theta < upper" e(theta_pl_lower) < e(theta) & e(theta) < e(theta_pl_upper)
    rcis "e: noplse" 0 stcoxem x1 x2 i.x3, shared(gid) noplse nolog
    check "   se_theta == se_theta_oim" e(se_theta) == e(se_theta_oim)
    check "   source oim" substr("`e(se_theta_source)'", 1, 3) == "oim"
    rcis "f: nolrtest" 0 stcoxem x1 x2 i.x3, shared(gid) nolrtest nolog
    check "   no ll_c" missing(e(ll_c))
    stcoxem x1 x2 i.x3, shared(gid) $TIGHT nolog
    tempname b1
    matrix `b1' = e(b)
    local t1 = e(theta)
    foreach o in "coxiter(3)" "accelerate(aitken)" "accelerate(none)" {
        quietly stcoxem x1 x2 i.x3, shared(gid) $TIGHT nolog `o'
        tempname b2
        matrix `b2' = e(b)
        cmpm `b2' `b1' 1e-7 "g: `o': b unchanged"
        cmps e(theta) `t1' 1e-7 "   `o': theta unchanged"
    }
    rcis "h: dots" 0 stcoxem x1 x2 i.x3, shared(gid) dots
    rcis "i: replay" 0 stcoxem
    rcis "j: replay nohr level(90) cformat" 0 stcoxem, nohr level(90) cformat(%9.3f)
    rcis "k: replay noheader nocoef" 0 stcoxem, noheader nocoef
    rcis "l: replay by stcox" 0 stcox
    rcis "m: no covariates" 0 stcoxem, shared(gid) nolog
    capture confirm matrix e(b)
    check "   no e(b)" _rc != 0
    check "   theta > 0" e(theta) > 0
    gen double x4 = 2*x1 + 3
    rcis "n: collinear term omitted" 0 stcoxem x1 x4 x2, shared(gid) nolog
    local cn : colfullnames e(b)
    check "   o.x4 in stripe" strpos("`cn'", "o.x4") > 0
    gen double x1big = x1 + 1e6
    rcis "o: covariate far from 0" 0 stcoxem x1big x2, shared(gid) nolog
    di as txt "   (informational) e(H0mean) = " e(H0mean)
end

* C6: integer pweights == expanded data with new group ids
capture program drop c6
program define c6
    simdata late
    quietly stset y [pweight=w], failure(d) id(id) time0(t0)
    stcoxem x1 x2 i.x3, shared(gid) nolog $TIGHT forceshared
    check "a: e(predict) stcoxem_p" "`e(predict)'" == "stcoxem_p"
    check "b: e(wtype) pweight" "`e(wtype)'" == "pweight"
    tempname bw
    matrix `bw' = e(b)
    local thw = e(theta)
    local llw = e(ll)
    quietly predict double eff_w, effects
    quietly predict double bch_w, basechazard
    quietly predict double mg_w, mgale partial
    * expanded
    gen long rid = _n
    quietly expand w
    bysort rid: gen int copy = _n
    gen long ngid = gid*10 + copy
    gen long nid = id*10 + copy
    quietly stset y, failure(d) id(nid) time0(t0)
    stcoxem x1 x2 i.x3, shared(ngid) nolog $TIGHT forceshared
    tempname bx
    matrix `bx' = e(b)
    cmpm `bw' `bx' 1e-7 "c: b weighted == expanded"
    cmps `thw' e(theta) 1e-7 "d: theta weighted == expanded"
    cmps `llw' e(ll) 1e-9 "e: ll weighted == expanded"
    quietly predict double eff_x, effects
    quietly predict double bch_x, basechazard
    quietly predict double mg_x, mgale partial
    keep if copy == 1
    cmpv eff_w eff_x 1e-6 "f: effects weighted == expanded"
    cmpv bch_w bch_x 1e-6 "g: basechazard weighted == expanded"
    cmpv mg_w mg_x 1e-6 "h: mgale partial weighted == expanded"
end

* C7: postestimation commands; lrtest and estat ic vs stcox's
capture program drop c7
program define c7
    simdata
    quietly stcox x1 x2 i.x3, shared(gid) breslow
    estimates store sF
    quietly stcox x1 i.x3, shared(gid) breslow
    estimates store sR
    quietly lrtest sF sR
    local lrs = r(chi2)
    stcoxem x1 x2 i.x3, shared(gid) nolog
    estimates store eF
    quietly estat ic
    tempname S
    matrix `S' = r(S)
    local aic = `S'[1,5]
    quietly stcoxem x1 i.x3, shared(gid) nolog
    estimates store eR
    quietly lrtest eF eR
    cmps r(chi2) `lrs' 1e-3 "a: lrtest chi2 vs stcox"
    estimates restore sF
    quietly estat ic
    matrix `S' = r(S)
    cmps `aic' `S'[1,5] 1e-6 "b: AIC vs stcox"
    estimates restore eF
    rcis "c: estat phtest" 0 estat phtest
    rcis "d: estat vce" 0 estat vce
    rcis "e: estat summarize" 0 estat summarize
    rcis "f: test" 0 test x1 x2
    rcis "g: lincom" 0 lincom x1 + x2, hr
    rcis "h: nlcom" 0 nlcom exp(_b[x1])
    rcis "i: margins" 0 margins x3
    rcis "j: estimates table" 0 estimates table eF eR, stats(theta se_theta ll)
    * estat gofplot exists from Stata 18 on
    if c(stata_version) >= 18 {
        rcis "k: estat gofplot" 0 estat gofplot
        capture noisily graph export "$TDIR/stcoxem_cert_gofplot.png", replace width(1200)
        if !_rc global PNGS $PNGS stcoxem_cert_gofplot.png
    }
    rcis "l: stcurve" 0 stcurve, survival at(x2=0) at(x2=1)
    capture noisily graph export "$TDIR/stcoxem_cert_stcurve.png", replace width(1200)
    if !_rc global PNGS $PNGS stcoxem_cert_stcurve.png
    graph drop _all
end

* C8: error codes
capture program drop c8
program define c8
    simdata
    rcis "a: shared() missing" 198 stcoxem x1
    rcis "b: vce(foo)" 198 stcoxem x1, shared(gid) vce(foo)
    rcis "c: vce(cluster) no variable" 198 stcoxem x1, shared(gid) vce(cluster)
    rcis "d: groups not nested in clusters" 498 stcoxem x1, shared(gid) vce(cluster x3)
    rcis "e: nolog with dots" 198 stcoxem x1, shared(gid) nolog dots
    rcis "f: reps(1)" 198 stcoxem x1, shared(gid) vce(bootstrap) reps(1)
    rcis "g: unknown option" 198 stcoxem x1, shared(gid) foo
    quietly stcoxem x1, shared(gid) nolog
    quietly replace x1 = x1 + 1
    rcis "h: predict after data change" 459 predict double z, mgale
    quietly regress x1 x2
    rcis "i: replay after regress" 301 stcoxem
    quietly stset y [iweight=w], failure(d) id(id) time0(t0)
    rcis "j: iweight from stset" 101 stcoxem x1, shared(gid)
    quietly stset, clear
    rcis "k: not stset" 119 stcoxem x1, shared(gid)
end

* C9 (optional): registry test set vs stcox, shared()
capture program drop c9
program define c9
    capture confirm file "$REALDATA"
    if _rc {
        di as txt "  (skipped: $REALDATA not found)"
        exit
    }
    use "$REALDATA", clear
    keep ID followup_years outcome drug GENDER DM age_entry
    quietly keep if ID<=200000
    quietly stset followup_years, enter(time 0) exit(time .) failure(outcome==1) id(ID)
    quietly stcox i.drug i.GENDER i.DM age_entry, shared(ID) breslow
    tempname bs
    matrix `bs' = e(b)
    local th = e(theta)
    local ll = e(ll)
    stcoxem i.drug i.GENDER i.DM age_entry, shared(ID) nolog
    tempname be
    matrix `be' = e(b)
    cmpm `be' `bs' 1e-5 "a: b vs stcox"
    cmps e(theta) `th' 1e-4 "b: theta vs stcox"
    cmps e(ll) `ll' 1e-6 "c: ll vs stcox"
end

* C10: delayed entry -- as stcox: 498 without forceshared
capture program drop c10
program define c10
    simdata late
    rcis "a: delayed entry, no forceshared" 498 stcoxem x1 x2 i.x3, shared(gid) nolog
    quietly stcox x1 x2 i.x3, shared(gid) breslow forceshared
    tempname bs
    matrix `bs' = e(b)
    local th = e(theta)
    local ll = e(ll)
    quietly predict double st_eff, effects
    quietly predict double st_mg, mgale
    stcoxem x1 x2 i.x3, shared(gid) nolog forceshared $TIGHT
    tempname be
    matrix `be' = e(b)
    cmpm `be' `bs' 1e-5 "b: b vs stcox forceshared"
    cmps e(theta) `th' 1e-4 "c: theta vs stcox forceshared"
    cmps e(ll) `ll' 1e-6 "d: ll vs stcox forceshared"
    quietly predict double em_eff, effects
    quietly predict double em_mg, mgale
    cmpv em_eff st_eff 1e-3 "e: effects vs stcox forceshared"
    cmpv em_mg st_mg 1e-4 "f: mgale vs stcox forceshared"
end

* C0 (informational, never fails): EM iterations to convergence
capture program drop c0
program define c0
    foreach dat in sim real {
        if "`dat'" == "sim" {
            simdata
            local spec x1 x2 i.x3, shared(gid)
        }
        else {
            capture confirm file "$REALDATA"
            if _rc continue
            use "$REALDATA", clear
            keep ID followup_years outcome drug GENDER DM age_entry
            quietly keep if ID<=200000
            quietly stset followup_years, enter(time 0) exit(time .) failure(outcome==1) id(ID)
            local spec i.drug i.GENDER i.DM age_entry, shared(ID)
        }
        quietly stcoxem `spec' vce(none) nolrtest $TIGHT
        local thT = e(theta)
        di as txt _n "  `dat': theta at tolerance(1e-11) = " %18.0g `thT' "  iter = " e(iter)
        di as txt "  " %-9s "accel" %10s "tol" %8s "iter" %6s "conv" %10s "sq att" %8s "sq acc" ///
            %14s "theta reldif"
        foreach acc in squarem aitken none {
            foreach tol in 1e-6 1e-7 1e-8 {
                quietly stcoxem `spec' vce(none) nolrtest maxiter(5000) ///
                    tolerance(`tol') accelerate(`acc')
                di as txt "  " %-9s "`acc'" %10s "`tol'" %8.0f e(iter) %6.0f e(converged) ///
                    %10.0f e(squarem_att) %8.0f e(squarem_acc) %14.2e reldif(e(theta), `thT')
            }
        }
        quietly stcoxem `spec' nolrtest
        di as txt "  default fit: iter " e(iter) " converged " e(converged) ///
            "  plse nonconverged refits " e(theta_profile_nonconv)
    }
end

* C11: every acceleration converges to the same solution (maxiter 2000)
capture program drop c11
program define c11
    foreach dat in sim simlate real {
        if "`dat'" == "sim" {
            simdata
            local spec x1 x2 i.x3, shared(gid)
        }
        else if "`dat'" == "simlate" {
            simdata late
            local spec x1 x2 i.x3, shared(gid) forceshared
        }
        else {
            capture confirm file "$REALDATA"
            if _rc continue
            use "$REALDATA", clear
            keep ID followup_years outcome drug GENDER DM age_entry
            quietly keep if ID<=200000
            quietly stset followup_years, enter(time 0) exit(time .) failure(outcome==1) id(ID)
            local spec i.drug i.GENDER i.DM age_entry, shared(ID)
        }
        quietly stcoxem `spec' vce(none) nolrtest $TIGHT
        local thT = e(theta)
        tempname bT
        matrix `bT' = e(b)
        foreach acc in squarem aitken none {
            quietly stcoxem `spec' vce(none) nolrtest accelerate(`acc') maxiter(2000)
            tempname bA
            matrix `bA' = e(b)
            di as txt "  `dat' `acc': iter " e(iter) " converged " e(converged)
            check "    converged" e(converged) == 1
            cmps e(theta) `thT' 1e-5 "    `dat' `acc': theta vs tight"
            cmpm `bA' `bT' 1e-5 "    `dat' `acc': b vs tight"
        }
    }
end

* ---- helpers for c12-c20 (from test_stcoxem.do) ----
* logtxt command: runs it and keeps its output in global S_LOGTXT
capture program drop logtxt
program define logtxt
    tempfile lf
    local ls = c(linesize)
    quietly set linesize 160
    quietly log using `"`lf'"', text replace name(tlogcap)
    capture noisily `0'
    local rc = _rc
    quietly log close tlogcap
    quietly set linesize `ls'
    mata: st_global("S_LOGTXT", invtokens(cat(st_local("lf"))', " "))
    if `rc' exit `rc'
end

capture program drop has
program define has
    args lbl txt
    mata: st_local("in", strofreal(strpos(st_global("S_LOGTXT"), st_local("txt")) > 0))
    di as txt "  `lbl': " cond(`in', "found", "NOT found") `" [`txt']"'
    assert `in'
end

capture program drop hasnot
program define hasnot
    args lbl txt
    mata: st_local("in", strofreal(strpos(st_global("S_LOGTXT"), st_local("txt")) > 0))
    di as txt "  `lbl': " cond(`in', "found (unexpected)", "absent") `" [`txt']"'
    assert !`in'
end

* isnew "label" names: these variables do not exist
capture program drop isnew
program define isnew
    gettoken lbl 0 : 0
    foreach v of local 0 {
        capture confirm variable `v', exact
        local rc = _rc
        di as txt "  `lbl': `v' " cond(`rc', "absent", "PRESENT")
        assert `rc' != 0
    }
end

* sets e(theta)
capture program drop settheta
program define settheta, eclass
    args th
    ereturn scalar theta = `th'
end

* defines the ado's Mata functions interactively ("drop": drops them)
capture program drop matafromado
program define matafromado
    args what
    capture mata: mata drop stcoxem_*()
    if "`what'" == "drop" exit
    quietly findfile stcoxem.ado
    local fn `"`r(fn)'"'
    tempfile mf
    mata: u_L = cat(st_local("fn")); u_s = strtrim(u_L); u_a = selectindex(u_s :== "mata:"); u_e = selectindex(u_s :== "end")
    mata: u_e = select(u_e, u_e :> u_a[1]); u_fh = fopen(st_local("mf"), "w"); fput(u_fh, "version 16")
    mata: for (u_i = u_a[1]; u_i <= u_e[1]; u_i++) fput(u_fh, u_L[u_i]); fclose(u_fh)
    quietly run `"`mf'"'
end

* C12 (B1 B2): one group, one observation
capture program drop c12
program define c12
    simdata
    quietly replace gid = 1
    rcis "a: one shared() group (rev 56, B1)" 198 stcoxem x1 x2 i.x3, shared(gid) nolog
    simdata
    quietly keep in 1
    rcis "b: one observation (rev 56, B2)" 198 stcoxem x1 x2 i.x3, shared(gid) nolog
end

* C13 (B17 B19): factor-variable terms and omitted terms as stcox
capture program drop c13
program define c13
    tempname bs be
    simdata
    gen double zc1 = x1*(x3 == 1)
    gen byte zf2 = (x3 == 2 & x2 == 0)
    gen double x1c = x1
    gen byte fb = cond(x3 == 1, 1, mod(id, 2))
    local m1 c.x1#i.x3 x2
    local m2 i.x3#i.x2
    local m3 ibn.x3 x1
    local m4 c.x1#i.x3 zc1
    local m5 zf2 i.x3#i.x2
    local m6 x1c c.x1#i.x3
    local m7 i.x3##i.fb
    forvalues k = 1/7 {
        quietly stcox `m`k'', shared(gid) breslow
        matrix `bs' = e(b)
        quietly stcoxem `m`k'', shared(gid) nolog $TIGHT vce(none) nolrtest
        matrix `be' = e(b)
        local ns : colnames `bs'
        local ne : colnames `be'
        di as txt "  a`k' stcox:   `ns'" _n "     stcoxem: `ne'"
        check "a`k': column names == stcox's" "`ne'" == "`ns'"
        cmpm `be' `bs' 1e-5 "a`k': b vs stcox"
    }
    * postestimation and the Wald test with an estimated 1b. term
    quietly stcox `m1', shared(gid) breslow
    local df = e(df_m)
    quietly predict double xs, xb
    quietly predict double ms, mgale
    quietly stcoxem `m1', shared(gid) nolog $TIGHT
    check "b: e(df_m) == stcox's" e(df_m) == `df'
    quietly predict double xe, xb
    quietly predict double me, mgale
    cmpv xe xs 1e-5 "b: predict xb vs stcox"
    cmpv me ms 1e-5 "b: predict mgale vs stcox"
    * labels of the vce(none) table; the note names the term without b.
    logtxt stcoxem `m1', shared(gid) nolog vce(none) nolrtest
    mata: st_numscalar("u_n", strpos(st_global("S_LOGTXT"), "(base)") + strpos(st_global("S_LOGTXT"), "(omitted)"))
    check "c: vce(none) table: 1b.x3#c.x1 is estimated" scalar(u_n) == 0
    logtxt stcoxem `m4', shared(gid) nolog vce(none) nolrtest
    mata: st_numscalar("u_n", strpos(st_global("S_LOGTXT"), "(omitted)"))
    check "d: vce(none) table: collinear term (omitted)" scalar(u_n) > 0
    mata: st_numscalar("u_n", strpos(st_global("S_LOGTXT"), "note: 1.x3#c.x1 omitted because of collinearity"))
    check "d: note names 1.x3#c.x1" scalar(u_n) > 0
    logtxt stcoxem i.x3 x1, shared(gid) nolog vce(none) nolrtest
    mata: st_numscalar("u_n", strpos(st_global("S_LOGTXT"), "(base)"))
    check "e: vce(none) table: 1b.x3 (base)" scalar(u_n) > 0
    quietly stcoxem `m1', shared(gid) nolog vce(bootstrap) reps(3) bsseed(1)
    check "f: bootstrap with an estimated 1b. term" e(boot_reps) == 3
end

* C14 (B18, B1 B2): strata without failures; input checks
capture program drop c14
program define c14
    tempname b V sc
    simdata
    sort gid id
    by gid: gen byte cand = (_n == 1) & d == 0 & _N > 1
    by gid: gen byte candf = (_n == 1) & d == 1 & _N > 1
    gen int nc = sum(cand)
    gen int ncf = sum(candf)
    gen byte st_a = cond(cand & nc <= 20, 3, 1 + mod(id, 2))
    gen byte st_r = cond(candf & ncf == 1, 3, st_a)
    gen byte st_c = cond(cand & nc == 1, 3, 1 + mod(id, 2))
    quietly count if st_a == 3
    check "a0: 20 records form stratum 3" r(N) == 20
    foreach vce in oim robust {
        quietly stcoxem x1 x2 i.x3 if st_a < 3, shared(gid) strata(st_a) nolog $TIGHT vce(`vce')
        matrix `b' = e(b)
        matrix `V' = e(V)
        foreach s in theta se_theta ll ll_c {
            tempname r_`s'
            scalar `r_`s'' = e(`s')
        }
        local n = e(N)
        quietly stcoxem x1 x2 i.x3, shared(gid) strata(st_a) nolog $TIGHT vce(`vce')
        check "a: the failure-free stratum is in the sample" e(N) == `n' + 20 & e(N_strata) == 3
        tempname b2 V2
        matrix `b2' = e(b)
        matrix `V2' = e(V)
        cmpm `b2' `b' 1e-7 "a: `vce': b unchanged"
        cmpm `V2' `V' 1e-7 "a: `vce': V unchanged"
        cmps e(theta) `r_theta' 1e-7 "a: `vce': theta unchanged"
        cmps e(se_theta) `r_se_theta' 1e-4 "a: `vce': se_theta unchanged"
        cmps e(ll) `r_ll' 1e-9 "a: `vce': ll unchanged"
        cmps e(ll_c) `r_ll_c' 1e-9 "a: `vce': ll_c unchanged"
    }
    rcis "b: no covariates" 0 stcoxem, shared(gid) strata(st_a) nolog vce(none)
    rcis "c: one-record stratum, censored" 0 stcoxem x1 x2 i.x3, shared(gid) strata(st_c) nolog vce(none)
    quietly stcoxem x1 x2 i.x3, shared(gid) strata(st_r) nolog vce(bootstrap) reps(10) bsseed(1)
    di as txt "  d: bootstrap replications used: " e(N_reps)
    check "d: bootstrap with a rare-failure stratum" e(N_reps) >= 5
    * predict after a weighted fit solves for the frailties itself
    quietly stset y [pw=w], failure(d) id(id) time0(t0)
    quietly stcoxem x1 x2 i.x3 if st_a < 3, shared(gid) strata(st_a) nolog $TIGHT vce(none)
    quietly predict double e1 if e(sample), effects
    quietly stcoxem x1 x2 i.x3, shared(gid) strata(st_a) nolog $TIGHT vce(none)
    quietly predict double e2 if e(sample), effects
    quietly replace e2 = . if st_a == 3
    cmpv e2 e1 1e-6 "e: weighted: predict effects unchanged"
    * input checks
    simdata
    gen byte one = 1
    gen str3 ones = "a"
    rcis "f: string shared(), one group" 198 stcoxem x1, shared(ones) nolog
    rcis "g: one group and no failures" 198 stcoxem x1 if d == 0, shared(one) nolog
    rcis "h: no failures in the sample" 498 stcoxem x1 if d == 0, shared(gid) nolog
    quietly summarize gid, meanonly
    local glast = r(max)
    rcis "i: one group in the if sample" 198 stcoxem x1 if gid == `glast', shared(gid) nolog
end

* C15 (B14): predict notes frailties that did not converge
capture program drop c15
program define c15
    local note "frailties at the estimates did not converge"
    simdata
    quietly keep if gid <= 8
    quietly stset y [pweight=w], failure(d) id(id)
    quietly stcoxem x1, shared(gid) nolog vce(none) nolrtest
    check "a: e(predict) stcoxem_p" "`e(predict)'" == "stcoxem_p"
    settheta 0.6
    logtxt predict double e1, effects
    hasnot "b: effects, converged: no note" "`note'"
    logtxt predict double s1, basesurv atfrailty
    hasnot "c: basesurv atfrailty, converged: no note" "`note'"
    check "d: e() restored" "`e(cmd)'" == "stcox_fr" & "`e(shared)'" == "gid" & "`e(predict)'" == "stcoxem_p"
    quietly predict double s0, basesurv
    gen double s0u = s0^exp(e1)
    cmpv s1 s0u 1e-10 "e: basesurv atfrailty == basesurv^u"
    settheta 1e6
    logtxt predict double e2, effects
    has "f: effects: note" "`note'"
    logtxt predict double m2, mgale
    has "g: mgale: note" "`note'"
    logtxt predict double s2, basesurv atfrailty
    has "h: basesurv atfrailty: note" "`note'"
    logtxt predict double s3, basesurv atfrailty(2)
    has "i: basesurv atfrailty(2): note" "`note'"
end

* C16 (B20): bootstrap with fewer than two usable replications
capture program drop c16
program define c16
    local bs vce(bootstrap) reps(3) bsseed(1)
    simdata
    quietly regress x1 x2
    capture noisily logtxt stcoxem x1, shared(gid) nolog nolrtest `bs' maxiter(1) generate(h16) ufrailty(u16)
    local rc = _rc
    check "a: no replication converged: 498" `rc' == 498
    has "a: message" "insufficient bootstrap replications: 0 of 3 converged"
    has "a: hint" "increase maxiter() (now 1) or reps()"
    check "b: earlier e() kept" "`e(cmd)'" == "regress"
    capture confirm variable h16
    local rc1 = _rc
    capture confirm variable u16
    local rc2 = _rc
    check "c: generate() and ufrailty() variables dropped" `rc1' != 0 & `rc2' != 0
    rcis "d: no covariates" 498 stcoxem, shared(gid) nolog nolrtest `bs' maxiter(1)
    * exactly one, then two usable: maxiter() from the iterations needed
    quietly stcoxem x1, shared(gid) nolog nolrtest `bs' maxiter(5000)
    check "e: all 3 converge" e(N_reps) == 3
    tempname it
    matrix `it' = e(boot_iter_all)
    mata: u_it = sort(vec(st_matrix(st_local("it"))), 1); st_numscalar("u_i1", u_it[1]); st_numscalar("u_i2", u_it[2])
    di as txt "  e: iterations: smallest " scalar(u_i1) ", second " scalar(u_i2)
    check "e: iterations differ" scalar(u_i2) > scalar(u_i1) + 1
    local m1 = scalar(u_i2) - 1
    local m2 = scalar(u_i2) + 1
    rcis "f: one usable replication" 498 stcoxem x1, shared(gid) nolog nolrtest `bs' maxiter(`m1')
    quietly stcoxem x1, shared(gid) nolog nolrtest `bs' maxiter(`m2')
    check "g: two usable replications are enough" inlist(e(N_reps), 2, 3) & _se[x1] > 0 & !missing(_se[x1])
end

* C17 (B21): missing or out-of-range theta ends the EM
capture program drop c17
program define c17
    matafromado
    mata: u_o = J(4,1,1); u_z = J(4,1,0)
    mata: st_numscalar("u_a", stcoxem_theta_step(u_o, u_z, u_o, ., 100, 1e-10))
    check "a: theta missing" missing(scalar(u_a))
    mata: st_numscalar("u_a", stcoxem_theta_step(u_o, u_z, u_o, 1e-9, 100, 1e-10))
    check "b: theta below 1e-8" missing(scalar(u_a))
    mata: st_numscalar("u_a", stcoxem_theta_step(u_o, u_z, u_o, 2e6, 100, 1e-10))
    check "c: theta above 1e6" missing(scalar(u_a))
    mata: st_numscalar("u_a", stcoxem_theta_step(u_o, u_z, u_z, 0.5, 100, 1e-10))
    check "d: weights sum to 0" missing(scalar(u_a))
    mata: st_numscalar("u_a", stcoxem_theta_step(1.2*u_o, u_z, u_o, 0.5, 100, 1e-10))
    check "e: an ordinary step is not missing" scalar(u_a) > 1e-8 & scalar(u_a) < 1e6
    * the EM itself (3 groups of 2, no covariates) started at a missing theta
    mata: u_b = u_t = u_it = u_cv = u_H0 = u_Hi = u_Di = u_ll = u_of = u_n1 = u_n2 = u_n3 = u_n4 = u_n5 = u_n6 = .
    mata: stcoxem_em_core(J(6,1,0), (1::6), (1\1\0\1\1\0), J(6,1,1), (1\1\2\2\3\3), 3, J(6,1,1), 1, J(6,0,.), 0, J(1,0,.), 6, 50, 1, 1e-6, 1e-7, 2, 0, 0, 0, J(0,1,.), ., u_b, u_t, u_it, u_cv, u_H0, u_Hi, u_Di, u_ll, u_of, u_n1, u_n2, u_n3, u_n4, u_n5, u_n6)
    mata: st_numscalar("u_t", u_t); st_numscalar("u_it", u_it); st_numscalar("u_cv", u_cv)
    di as txt "  f: EM from a missing theta: theta " scalar(u_t) "  iterations " scalar(u_it) "  converged " scalar(u_cv)
    check "f: stops at once, not converged" missing(scalar(u_t)) & scalar(u_it) == 1 & scalar(u_cv) == 0
    matafromado drop
end

* C18 (B22): no generate()/ufrailty() variable left after an error
capture program drop c18
program define c18
    simdata
    gen byte z1 = x3 == 1
    quietly regress x1 x2
    unab v0 : _all
    local o shared(gid) nolog nolrtest vce(none)
    * a-c: names
    rcis "a: ufrailty() exists" 110 stcoxem x1, `o' generate(h18) ufrailty(x2)
    isnew "a" h18
    rcis "b: generate() exists" 110 stcoxem x1, `o' generate(x2) ufrailty(u18)
    isnew "b" u18
    capture noisily logtxt stcoxem x1, `o' generate(h18) ufrailty(h18)
    local rc = _rc
    check "c: same name twice: 110" `rc' == 110
    has "c: message" "generate() and ufrailty() must name different variables"
    isnew "c" h18
    * d: error inside Mata, twice (z1 is constant within the strata)
    rcis "d: not identified" 459 stcoxem z1 x1, `o' strata(x3) generate(h18) ufrailty(u18)
    isnew "d" h18 u18
    rcis "d: again" 459 stcoxem z1 x1, `o' strata(x3) generate(h18) ufrailty(u18)
    * e: nothing else changed
    unab v1 : _all
    check "e: same variables" "`v1'" == "`v0'"
    check "e: earlier e() kept" "`e(cmd)'" == "regress"
    * f: success
    quietly stcoxem x1 if x2 == 0, `o' generate(h18) ufrailty(u18)
    unab v1 : _all
    check "f: the two new variables, in order" "`v1'" == "`v0' h18 u18"
    local ty1 : type h18
    local ty2 : type u18
    check "f: double" "`ty1'" == "double" & "`ty2'" == "double"
    local l1 : variable label h18
    local l2 : variable label u18
    check "f: labels" strpos("`l1'", "baseline cumulative hazard") > 0 & strpos("`l2'", "posterior mean frailty") > 0
    quietly count if missing(h18) == e(sample) | missing(u18) == e(sample)
    check "f: filled exactly in e(sample)" r(N) == 0
    quietly summarize u18, meanonly
    check "f: frailties positive and not constant" r(min) > 0 & r(max) > r(min)
    * g: one option at a time gives the same values; neither gives none
    quietly stcoxem x1 if x2 == 0, `o' generate(h18b)
    unab v1 : _all
    check "g: generate() only" "`v1'" == "`v0' h18 u18 h18b"
    cmpv h18 h18b 1e-12 "g: same baseline"
    quietly stcoxem x1 if x2 == 0, `o' ufrailty(u18b)
    unab v1 : _all
    check "g: ufrailty() only" "`v1'" == "`v0' h18 u18 h18b u18b"
    cmpv u18 u18b 1e-12 "g: same frailties"
    quietly stcoxem x1 if x2 == 0, `o'
    unab v1 : _all
    check "h: neither" "`v1'" == "`v0' h18 u18 h18b u18b"
end

* C19 (B4): theta row and notes
capture program drop c19
program define c19
    simdata
    logtxt stcoxem x1 x2 i.x3, shared(gid) nolog
    local s : di %9.0g e(se_theta)
    local t : di %9.0g e(theta)
    has "a: theta in the theta row" `"theta |  `t'"'
    has "b: se_theta in the theta row" `"`t'  `s'"'
    has "c: plse note" "Standard error of theta from the profile likelihood."
    hasnot "d: no CI note without plci" "CI of theta from the profile likelihood"
    logtxt stcoxem x1 x2 i.x3, shared(gid) nolog noplse
    has "e: oim note" "Standard error of theta from the observed information"
    logtxt stcoxem x1 x2 i.x3, shared(gid) nolog plci level(90)
    local lo : di %9.0g e(theta_pl_lower)
    local up : di %9.0g e(theta_pl_upper)
    has "f: plci lower in the theta row" `"`lo'"'
    has "g: plci upper in the theta row" `"`lo'   `up'"'
    has "h: plci note at level(90)" "Note: 90% CI of theta from the profile likelihood."
    logtxt stcoxem, level(95)
    hasnot "i: replay at another level: no plci CI" "CI of theta from the profile likelihood"
    logtxt stcoxem x1 x2 i.x3, shared(gid) nolog vce(none)
    local h : di %10.0g exp(_b[x1])
    has "j: vce(none) table shows the hazard ratio" `"`h'"'
end

* C20 (B5): theta near 0
capture program drop c20b
program define c20b
    clear
    set seed 4711
    quietly set obs 300
    gen long gid = ceil(_n/3)
    gen double x1 = rnormal()
    gen double t = (-ln(runiform())/(0.1*exp(0.5*x1)))^(1/1.2)
    gen double c = 12*runiform()
    gen double y = ceil(min(t, c)*20)/20
    gen byte d = t <= c
    gen long id = _n
    quietly stset y, failure(d) id(id)
    quietly stcox x1, shared(gid) breslow
    local lls = e(ll)
    local ths = e(theta)
    quietly stcoxem x1, shared(gid) nolog noplse
    di as txt "  theta stcoxem " e(theta) "  stcox " `ths' "  ll " e(ll) " ll_c " e(ll_c) "  chi2_c " e(chi2_c)
    check "a: theta small" e(theta) < 0.2
    check "b: chi2_c >= 0, p_c <= 0.5" e(chi2_c) >= 0 & e(p_c) <= 0.5
    check "c: ll >= ll_c (theta free)" e(ll) >= e(ll_c) - 1e-6*abs(e(ll_c))
    cmps e(ll) `lls' 1e-5 "d: ll vs stcox"
    * round 2 (1010 survived b): one EM iteration leaves ll below ll_c, so
    * only the floor at 0 keeps chi2_c >= 0
    quietly stcoxem x1, shared(gid) nolog noplse maxiter(1)
    di as txt "  e: maxiter(1): ll " e(ll) "  ll_c " e(ll_c) "  chi2_c " e(chi2_c) "  p_c " e(p_c)
    check "e: maxiter(1): chi2_c >= 0, p_c <= 0.5" e(chi2_c) >= 0 & e(p_c) <= 0.5
end

* C20 (B3 B5 B9 B10 B11 B12 B16): the remaining items of revision_backlog.md
capture program drop c20
program define c20
    di as txt "  B5: theta near 0"
    c20b
    * B3: oim V and se_theta_oim, weighted == expanded
    tempname bw Vw bx Vx sw
    simdata
    quietly stset y [pweight=w], failure(d) id(id)
    quietly stcoxem x1 x2 i.x3, shared(gid) nolog $TIGHT nolrtest noplse
    matrix `bw' = e(b)
    matrix `Vw' = e(V)
    scalar `sw' = e(se_theta_oim)
    gen long rid = _n
    quietly expand w
    bysort rid: gen int copy = _n
    gen long ngid = gid*10 + copy
    gen long nid = id*10 + copy
    quietly stset y, failure(d) id(nid)
    quietly stcoxem x1 x2 i.x3, shared(ngid) nolog $TIGHT nolrtest noplse
    matrix `bx' = e(b)
    matrix `Vx' = e(V)
    cmpm `bw' `bx' 1e-7 "B3: b weighted == expanded"
    cmpm `Vw' `Vx' 1e-6 "B3: oim V weighted == expanded"
    cmps `sw' e(se_theta_oim) 1e-6 "B3: se_theta_oim weighted == expanded"
    * B9: no id() in stset; B11: e(mem_est)
    simdata
    quietly stset y, failure(d)
    quietly stcoxem x1 x2 i.x3, shared(gid) nolog vce(none) nolrtest generate(dh0)
    quietly summarize dh0
    cmps e(H0mean) r(mean) 1e-10 "B9: no id(): H0mean = mean of generate()"
    check "B11: e(mem_est) posted" e(mem_est) > 0 & !missing(e(mem_est))
    * B10: subjects that span groups, in and out of the sample
    simdata
    quietly stsplit sp, at(2)
    bysort id (_t): gen byte last = _n == _N & _N > 1
    quietly summarize id if last, meanonly
    local sid = r(min)
    quietly replace gid = 99999 if id == `sid' & last
    quietly stcoxem x1 x2 i.x3, shared(gid) nolog vce(none) nolrtest forceshared
    check "B10: sh_warn when a subject spans groups" "`e(sh_warn)'" == "sh_warn"
    quietly replace x1 = . if id == `sid'
    quietly stcoxem x1 x2 i.x3, shared(gid) nolog vce(none) nolrtest forceshared
    check "B10: not when the subject is outside the sample" "`e(sh_warn)'" == ""
    * B12: the help file states the version requirement
    quietly findfile stcoxem.sthlp
    local f `"`r(fn)'"'
    mata: st_numscalar("u_n", any(strpos(cat(st_local("f")), "Stata 16 or later")))
    check "B12: the help file says Stata 16 or later" scalar(u_n) == 1
    * B16: time-series operators refused
    simdata
    bysort gid (id): gen int seq = _n
    quietly tsset gid seq
    rcis "B16: time-series operator" 101 stcoxem x2 L.x1, shared(gid) nolog vce(none) nolrtest
end

* ======================= tvc() (1.1.0) ==================================
* cmpbn Be Bs tol "label": each column of Bs (stcox) is looked up by name in
* Be (stcoxem); reldif < tol for all, then the same number of columns
capture program drop cmpbn
program define cmpbn
    args Be Bs tol lbl
    local cs : colfullnames `Bs'
    local ce : colfullnames `Be'
    di as txt "  `lbl'"
    di as txt "    stcox:   `cs'"
    di as txt "    stcoxem: `ce'"
    local bad 0
    local i 0
    foreach c of local cs {
        local ++i
        local j = colnumb(`Be', "`c'")
        if missing(`j') {
            di as err "    `c' not in stcoxem's e(b)"
            local bad 1
            continue
        }
        tempname x y
        scalar `x' = `Be'[1, `j']
        scalar `y' = `Bs'[1, `i']
        di as txt "    " %-22s "`c'" as res %14.0g `x' %14.0g `y' ///
            as txt "  reldif " %9.2e reldif(`x', `y')
        if reldif(`x', `y') >= `tol' local bad 1
    }
    assert `bad' == 0
    assert colsof(`Be') == colsof(`Bs')
end

* tvcfit "label" "main" "tvc" "texp" "opts": stcox, shared(gid) tvc() texp()
* breslow vs stcoxem with the same specification on the data in memory
* (texp "" = default)
capture program drop tvcfit
program define tvcfit
    args lbl main tvc texp opts
    local tx
    if `"`texp'"' != "" local tx `"texp(`texp')"'
    di as txt "  `lbl': stcox `main', shared(gid) tvc(`tvc') `tx' breslow `opts'"
    quietly stcox `main', shared(gid) tvc(`tvc') `tx' breslow `opts'
    tempname bs Vs be Ve
    matrix `bs' = e(b)
    matrix `Vs' = e(V)
    local th = e(theta)
    local seth = e(se_theta)
    local ll = e(ll)
    local Ns = e(N_sub)
    local Nf = e(N_fail)
    local stvc `"`e(tvc)'"'
    local stexp `"`e(texp)'"'
    tempvar sxb uf exb eef lnu
    quietly predict double `sxb', xb
    stcoxem `main', shared(gid) tvc(`tvc') `tx' nolog $TIGHT ufrailty(`uf') `opts'
    matrix `be' = e(b)
    matrix `Ve' = e(V)
    di as txt `"  (info) e(tvc): stcox `stvc' | stcoxem `e(tvc)'"'
    di as txt `"  (info) e(texp): stcox `stexp' | stcoxem `e(texp)'"'
    check "`lbl'a: converged" e(converged) == 1
    check "`lbl'b: e(predict) stcoxem_p, e(k_eform) 2" "`e(predict)'" == "stcoxem_p" & e(k_eform) == 2
    cmpbn `be' `bs' 1e-5 "`lbl'c: b vs stcox (by name)"
    cmps e(theta) `th' 1e-4 "`lbl'd: theta vs stcox"
    cmps e(ll) `ll' 1e-6 "`lbl'e: ll vs stcox"
    cmps e(se_theta) `seth' 2e-3 "`lbl'f: se_theta (plse) vs stcox"
    cmps e(N_sub) `Ns' 1e-12 "`lbl'g: N_sub"
    cmps e(N_fail) `Nf' 1e-12 "`lbl'h: N_fail"
    * oim SEs within 10% of stcox's, matched by name
    local cs : colfullnames `bs'
    local i 0
    foreach c of local cs {
        local ++i
        local j = colnumb(`be', "`c'")
        if `Vs'[`i', `i'] > 0 & !missing(`j') {
            cmps sqrt(`Ve'[`j',`j']) sqrt(`Vs'[`i',`i']) 0.10 "`lbl'i: SE `c' (10%)"
        }
    }
    quietly predict double `exb', xb
    cmpv `exb' `sxb' 1e-5 "`lbl'j: predict xb vs stcox"
    quietly predict double `eef', effects
    quietly gen double `lnu' = ln(`uf')
    cmpv `eef' `lnu' 1e-6 "`lbl'k: effects == ln ufrailty()"
end

* C21: tvc() with the default texp(_t)
capture program drop c21
program define c21
    simdata
    tvcfit "c21" "x1 x2 i.x3" "x2" "" ""
end

* C22: a variable in both varlist and tvc(), two tvc variables, ln(_t)
capture program drop c22
program define c22
    simdata
    tvcfit "c22" "x1 x2 i.x3" "x1 x2" "ln(_t)" ""
end

* C23: factor variable in tvc(), step function of time
capture program drop c23
program define c23
    simdata
    tvcfit "c23" "x1 x2" "i.x3" "_t>2" ""
end

* C24: delayed entry with tvc(): 498 without forceshared, as stcox
capture program drop c24
program define c24
    simdata late
    rcis "c24a: delayed entry, tvc(), no forceshared" 498 ///
        stcoxem x1 x2, shared(gid) tvc(x2) texp(ln(_t)) nolog
    tvcfit "c24" "x1 x2 i.x3" "x2" "ln(_t)" "forceshared"
end

* ======================= parallel() =====================================
* parcmp "label" model...: the fit with parallel(auto) equals the one without
* (same bsseed): b, V, theta, its SE, every replication, the random-number state
capture program drop parcmp
program define parcmp
    gettoken lbl 0 : 0
    local fp = cond(c(os) == "Windows", "", "forceparallel")
    local p0 = c(processors)
    quietly stcoxem `0' vce(bootstrap) bsseed(12345)
    local rng `"`c(rngstate)'"'
    tempname b V bt it oc bb V2 bt2 it2 oc2 bb2
    matrix `b' = e(b)
    matrix `V' = e(V)
    matrix `bb' = e(boot_beta_all)
    matrix `bt' = e(boot_theta_all)
    matrix `it' = e(boot_iter_all)
    matrix `oc' = e(boot_outcome_all)
    local th = e(theta)
    local se = e(se_theta)
    local ll = e(ll)
    check "`lbl'a: no parallel results without parallel()" missing(e(boot_reps_parallel)) & missing(e(boot_workers))
    stcoxem `0' vce(bootstrap) bsseed(12345) parallel(auto) `fp'
    di as txt "  (info) " e(boot_reps_parallel) " of " e(boot_reps) " replications by " e(boot_workers) " processes"
    check "`lbl'b: every replication by the processes" e(boot_reps_parallel) == e(boot_reps) & e(boot_workers) >= 1
    check "`lbl'c: random-number state" `"`c(rngstate)'"' == `"`rng'"'
    check "`lbl'd: processors setting" c(processors) == `p0'
    tempname b2
    matrix `b2' = e(b)
    matrix `V2' = e(V)
    cmpm `b2' `b' 1e-12 "`lbl'e: b"
    cmpm `V2' `V' 1e-12 "`lbl'f: V"
    matrix `bb2' = e(boot_beta_all)
    matrix `bt2' = e(boot_theta_all)
    matrix `it2' = e(boot_iter_all)
    matrix `oc2' = e(boot_outcome_all)
    cmpm `bb2' `bb' 1e-12 "`lbl'g: b of each replication"
    cmpm `bt2' `bt' 1e-12 "`lbl'h: theta of each replication"
    cmpm `it2' `it' 1e-12 "`lbl'i: iterations of each replication"
    cmpm `oc2' `oc' 1e-12 "`lbl'j: outcome of each replication"
    cmps e(theta) `th' 1e-12 "`lbl'k: theta"
    cmps e(se_theta) `se' 1e-12 "`lbl'l: se_theta"
    cmps e(ll) `ll' 1e-12 "`lbl'm: ll"
end

* C25: parallel() gives the results of the bootstrap without it
capture program drop c25
program define c25
    simdata late
    quietly gen byte st = mod(gid, 2)
    quietly stset y [pweight=w], failure(d) id(id) time0(t0)
    parcmp "c25 weights, strata: " x1 x2 i.x3, shared(gid) strata(st) forceshared nolog reps(6) maxiter(5000)
    simdata
    parcmp "c25 tvc: " x1 i.x3, shared(gid) nolog reps(4) tvc(x2) texp(ln(_t)) maxiter(5000)
end

* C26: option rules, notes, no job folder left, help
capture program drop c26
program define c26
    simdata
    local tmp `"`c(tmpdir)'"'
    local d0 : dir `"`tmp'"' dirs "stcoxem_par_*"
    local fp = cond(c(os) == "Windows", "", "forceparallel")
    local bs vce(bootstrap) reps(3) bsseed(1)
    rcis "a: parallel(0)" 198 stcoxem x1, shared(gid) nolog `bs' parallel(0)
    rcis "b: parallel(many)" 198 stcoxem x1, shared(gid) nolog `bs' parallel(many)
    logtxt stcoxem x1, shared(gid) nolog vce(none) parallel(2)
    has "c: ignored without the bootstrap" "parallel() is used only with vce(bootstrap); option ignored."
    logtxt stcoxem x1, shared(gid) nolog `bs' maxiter(5000) parallel(2) `fp'
    hasnot "d: no note" "note: parallel()"
    check "d: at most two processes" inrange(e(boot_workers), 1, 2) & e(boot_reps_parallel) == 3
    if c(os) != "Windows" {
        logtxt stcoxem x1, shared(gid) nolog `bs' maxiter(5000) parallel(2)
        has "e: ignored on Linux and Mac" "ignored on this operating system"
        check "e: no parallel results" missing(e(boot_reps_parallel))
    }
    capture noisily stcoxem x1, shared(gid) nolog `bs' maxiter(1) parallel(2) `fp'
    local rc = _rc
    check "f: no replication converged: 498" `rc' == 498
    local d1 : dir `"`tmp'"' dirs "stcoxem_par_*"
    check "g: no job folder left" `"`: list d1 - d0'"' == ""
    quietly findfile stcoxem.sthlp
    local f `"`r(fn)'"'
    mata: st_numscalar("u_n", any(strpos(cat(st_local("f")), "{opt par:allel(auto|#)}")) & any(strpos(cat(st_local("f")), "{opt forcep:arallel}")))
    check "h: the help file has both options" scalar(u_n) == 1
end

* C27: net install as a user does it, into a temporary PLUS folder, and
* parallel() from the installed files. $TDIR is off the ado-path meanwhile and the
* working directory is an empty folder, so no other copy can be found.
capture program drop c27
program define c27
    local fp = cond(c(os) == "Windows", "", "forceparallel")
    foreach f in stcoxem.pkg stata.toc stcoxem.jar {
        confirm file "$TDIR/`f'"
    }
    local here `"`c(pwd)'"'
    local plus0 : sysdir PLUS
    tempfile base
    local base = subinstr(`"`base'"', char(92), "/", .)
    local base = regexr(`"`base'"', "[.]tmp$", "") + "_stcoxem_inst"
    mkdir `"`base'"'
    mkdir `"`base'/plus"'
    mkdir `"`base'/work"'
    simdata
    quietly save `"`base'/sim.dta"'
    discard
    capture noisily {
        quietly adopath - "$TDIR"
        quietly cd `"`base'/work"'
        sysdir set PLUS `"`base'/plus/"'
        net set ado `"`base'/plus"'
        net install stcoxem, from("$TDIR") replace
        foreach f in stcoxem.ado stcoxem_p.ado stcoxem.sthlp stcoxem_postestimation.sthlp stcoxem.jar {
            findfile `f'
            local p = lower(subinstr(`"`r(fn)'"', char(92), "/", .))
            local q = lower(`"`base'/plus"')
            check "a: `f' is the installed copy" strpos(`"`p'"', `"`q'"') == 1
        }
        use `"`base'/sim.dta"', clear
        stcoxem x1 x2, shared(gid) nolog vce(bootstrap) reps(3) bsseed(1) maxiter(5000) parallel(2) `fp'
        check "b: parallel() from the installed copy" e(boot_reps_parallel) == 3
    }
    local rc = _rc
    * back to the files of $TDIR; discard frees the installed jar
    discard
    capture noisily ado uninstall stcoxem, from(`"`base'/plus"')
    local urc = _rc
    sysdir set PLUS `"`plus0'"'
    net set ado PLUS
    quietly cd `"`here'"'
    quietly adopath ++ "$TDIR"
    foreach f in sim.dta plus/stata.trk plus/backup.trk {
        capture erase `"`base'/`f'"'
    }
    foreach d in plus/s plus/jar plus work "" {
        capture rmdir `"`base'/`d'"'
    }
    if `rc' exit `rc'
    check "c: uninstalled" `urc' == 0
    quietly findfile stcoxem.ado
    local p = lower(subinstr(`"`r(fn)'"', char(92), "/", .))
    local q = lower(subinstr("$TDIR", char(92), "/", .))
    check "d: the files of TDIR are found again" strpos(`"`p'"', `"`q'"') == 1
end

* C28 (B8, B11, B23, B24). Data and expected values: ref/profile_ref.py in claude_communication, which maximises the
* marginal likelihood directly. Each row of D: gid y d x z. certd5: 8 groups, theta 1.56; certd6: maximum at theta = 0.
capture program drop certd5
program define certd5
    clear
    local D ""
    local D `D' 1 33 0 -2.55 1  1 3 1 1.35 0  1 40 0 0.55 1  1 4 1 0.38 1  1 5 1 1.80 0  1 6 0 -0.82 0
    local D `D' 2 7 1 -0.86 0  2 22 1 0.21 1  2 3 1 -0.53 0  2 35 1 0.04 1  2 6 1 -0.12 1  2 39 0 0.70 1
    local D `D' 3 21 0 -1.52 1  3 28 1 0.29 0  3 48 0 1.45 1  3 39 1 0.43 0  3 10 0 -0.06 1  3 40 0 0.55 1
    local D `D' 4 23 0 -0.66 0  4 48 0 0.28 1  4 5 0 0.19 0  4 46 0 1.42 0  4 6 0 0.15 1  4 23 0 0.32 1
    local D `D' 5 6 0 -1.73 1  5 34 0 -0.80 1  5 43 0 -0.51 1  5 11 0 -0.67 0  5 46 0 0.83 1  5 39 0 0.40 0
    local D `D' 6 1 1 0.56 1  6 7 1 0.13 0  6 1 0 0.15 1  6 1 1 0.14 1  6 5 1 -0.12 1  6 17 1 -0.31 1
    local D `D' 7 26 0 -1.43 0  7 3 0 -2.16 0  7 37 0 0.18 0  7 3 1 1.35 0  7 11 1 0.71 1  7 15 0 0.09 1
    local D `D' 8 3 1 1.04 0  8 8 1 1.27 1  8 7 1 1.04 0  8 8 1 1.03 0  8 10 1 0.10 1  8 17 1 0.86 1
    mata: st_matrix("u_D", colshape(strtoreal(tokens(st_local("D"))), 5))
    quietly svmat double u_D
    matrix drop u_D
    rename (u_D1 u_D2 u_D3 u_D4 u_D5) (gid y d x z)
    assert _N == 48
    quietly stset y, failure(d)
end
capture program drop certd6
program define certd6
    clear
    local D ""
    local D `D' 1 15 0 0.82 1  1 8 1 0.45 0  2 16 0 0.29 0  2 7 0 -0.16 1  2 24 1 -0.29 1  3 22 1 1.29 0
    local D `D' 4 6 1 -0.17 1  4 38 0 -0.12 1  5 23 0 0.65 1  5 29 0 0.17 0  6 25 1 -0.07 0  6 33 0 0.04 1
    local D `D' 6 9 1 0.32 1  7 23 0 -1.07 0  7 10 1 -0.31 1  8 31 0 -1.11 1  9 12 1 -1.65 1  9 3 1 -0.81 0
    local D `D' 9 16 1 -0.35 0  9 8 1 0.78 0  10 4 1 0.88 0  10 10 1 0.45 0  10 6 0 -0.09 1  10 32 0 -0.14 1
    local D `D' 11 17 0 0.86 0  12 13 0 0.38 1  12 34 0 -0.69 1  13 8 1 0.01 1  13 9 1 0.67 0  13 2 1 0.62 1
    local D `D' 13 27 1 0.59 1  14 21 1 0.53 0  15 4 0 -0.32 0  15 5 1 -1.09 1  15 26 0 0.51 1  16 15 0 0.28 0
    local D `D' 16 10 0 -1.06 1  16 19 0 -0.39 1  17 15 0 -0.00 0  17 4 1 0.23 0  17 12 1 0.21 1  17 1 1 0.11 0
    local D `D' 18 22 0 0.83 1  18 1 1 1.32 0  18 5 1 2.87 0  18 2 0 0.09 1  19 5 1 0.96 1  20 16 1 1.11 1
    local D `D' 20 7 1 1.83 0  21 26 0 -0.02 1  21 2 0 -0.30 0  22 8 0 -0.56 0  22 2 1 -0.21 1  22 3 0 0.75 1
    local D `D' 22 22 0 -0.53 1  23 8 1 0.36 0  23 5 1 0.42 1  23 13 0 -0.70 0  23 32 0 0.20 1  24 33 0 -1.54 1
    local D `D' 24 1 1 -0.34 1  24 23 1 0.68 1  24 3 0 0.45 1  25 7 0 -1.03 0  25 21 0 -0.05 1  26 6 0 -0.63 0
    local D `D' 27 30 0 -0.73 1  28 9 1 0.63 0  29 2 1 -0.91 1  30 17 0 -1.39 0  30 8 1 0.14 1  30 21 0 -0.78 0
    local D `D' 31 6 1 -0.16 0  31 18 1 -0.29 0  31 4 0 0.95 0  31 9 1 -0.81 1  32 3 1 -0.04 1  32 7 1 -0.64 1
    local D `D' 32 13 1 -1.04 0  33 14 1 1.14 1  33 3 1 0.64 0  34 26 0 -2.28 0  34 19 1 -1.31 0  34 8 1 0.07 1
    local D `D' 34 2 0 -0.01 0  35 45 0 -0.34 0  35 22 0 -0.49 1  35 10 0 -0.05 1  36 6 0 -1.22 0
    local D `D' 36 18 0 -1.68 0  36 11 1 -1.20 0  36 5 0 0.12 0  37 20 0 -0.18 1  38 14 0 -0.75 0
    local D `D' 38 20 1 -0.26 0  39 27 0 -0.87 1  39 9 0 -0.48 1  39 1 1 0.94 1  39 3 0 -2.28 0  40 29 1 -1.18 1
    local D `D' 40 5 1 0.90 0  41 13 1 0.62 1  41 16 1 -0.61 0  41 7 0 -0.51 1  42 1 1 -0.67 0  42 42 0 -1.13 1
    local D `D' 42 8 0 1.38 1  43 36 1 0.88 1  43 19 0 0.04 1  44 13 1 0.20 0  44 12 1 1.77 0  44 39 0 -0.42 1
    local D `D' 44 5 0 -0.20 0  45 8 1 -1.52 0  45 1 0 0.29 1  46 14 1 0.51 1  46 37 1 -0.09 1  47 33 0 -1.18 1
    local D `D' 48 2 1 0.17 1  48 10 1 -0.44 1  48 3 1 2.18 1  48 22 1 1.11 1  49 23 0 -1.31 1  49 24 1 -0.83 1
    local D `D' 49 20 1 0.74 0  49 35 0 -1.59 1  50 47 0 0.06 1  50 31 1 -1.30 1  50 13 1 0.27 0  50 10 1 1.20 0
    local D `D' 51 2 1 0.75 0  51 11 0 -1.09 0  51 4 0 -0.56 1  52 7 0 1.31 0  53 17 1 -0.73 1  53 12 0 -0.53 0
    local D `D' 53 14 1 1.06 1  54 27 1 0.40 1  54 14 0 -1.81 0  54 3 1 0.69 1  55 3 1 0.85 0  55 3 1 0.09 1
    local D `D' 55 15 1 -1.43 1  55 10 1 1.26 0  56 37 1 0.71 0  56 1 1 1.86 0  56 1 0 -0.51 0  56 10 0 -1.41 0
    local D `D' 57 2 1 0.72 0  57 15 1 -0.30 1  57 7 1 -0.32 1  58 15 0 -0.33 0  58 3 1 0.95 1  59 7 1 0.14 0
    local D `D' 59 12 0 1.11 1  59 18 1 -1.62 0  59 22 1 -0.60 0  60 17 1 -0.57 1  60 7 0 -2.17 1
    local D `D' 60 23 1 -0.75 1  60 41 0 0.11 1
    mata: st_matrix("u_D", colshape(strtoreal(tokens(st_local("D"))), 5))
    quietly svmat double u_D
    matrix drop u_D
    rename (u_D1 u_D2 u_D3 u_D4 u_D5) (gid y d x z)
    assert _N == 161
    quietly stset y, failure(d)
end

capture program drop c28
program define c28
    certd5
    local N = _N
    quietly stcoxem x z, shared(gid) nolog plci
    cmps e(theta) 1.56127577644 1e-5 "a: theta"
    cmps e(se_theta) 1.03336612664 1e-5 "a: se_theta (plse)"
    cmps e(theta_pl_lower) 0.358842901311 3e-5 "a: 95% lower limit"
    cmps e(theta_pl_upper) 5.71541895504 3e-5 "a: 95% upper limit"
    cmps e(mem_est) "(8*`N'*(2+6) + 8*3*`N'*2)/1024^2" 1e-12 "b: e(mem_est), oim"
    quietly stcoxem x z, shared(gid) nolog plci level(90)
    cmps e(theta_pl_lower) 0.475137866396 3e-5 "a: 90% lower limit"
    cmps e(theta_pl_upper) 4.61536306605 3e-5 "a: 90% upper limit"
    quietly stcoxem x z, shared(gid) nolog vce(bootstrap) reps(3) bsseed(1)
    cmps e(mem_est) "(8*`N'*(2+6) + 8*3*2)/1024^2" 1e-12 "b: e(mem_est), bootstrap"
    * resample of groups 3 1 3 from records in the order of groups 2 1 3 1 3 3
    matafromado
    mata: stcoxem_clusrows((2\1\3\1\3\3), u_o=., u_i=.)
    mata: stcoxem_resample((3\1\3), u_o, u_i, 3, u_r=., u_g=.)
    mata: st_numscalar("u_ok", u_r == (3\5\6\2\4\3\5\6) & u_g == (1\1\1\2\2\3\3\3))
    check "c: resample" scalar(u_ok) == 1
    matafromado drop
    certd6
    logtxt stcoxem x z, shared(gid) nolog plci
    check "d: no SE of theta" missing(e(se_theta)) & "`e(se_theta_source)'" == "none (log likelihood rises toward theta=0)"
    has "d: note" "No standard error of theta"
    check "d: the interval reaches 0" reldif(e(theta_pl_lower), 1e-6) < 1e-9
    cmps e(theta_pl_upper) 0.26735422678 0.02 "d: 95% upper limit"
end

* ======================= run ============================================
local tl = cond("$TONLY" == "", "0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28", "$TONLY")
foreach k of local tl {
    runtest c`k'
}

local rc 0
if "$FAILED" != "" {
    di as err _n "FAILED: $FAILED"
    local rc 9
}
else di as res _n "STCOXEM 1.2.1 CERTIFICATION PASSED"
di as txt _n "<<<SUMMARY stcoxem_cert"
di "Stata " c(stata_version) " " c(os) " " c(current_date) " " c(current_time)
di "run: $C_DONE"
di "failed: " cond("$FAILED" == "", "none", "$FAILED")
di "SUMMARY>>>"
log close tlog
capture noisily ghlog using "`logf'", repo(szabobarnaKI/claude_communication) path(logs/stcoxem/) rc(`rc')
foreach f of global PNGS {
    capture noisily ghlog using "$TDIR/`f'", repo(szabobarnaKI/claude_communication) path(logs/stcoxem/)
}
if !`had' adopath - "$TDIR"
exit `rc'
