*! version 1.2.1  26dec2026  Barna Szabo-Soderberg

* Cox model with shared gamma frailty, fit by the EM algorithm of Klein (1992).
* https://github.com/szabobarnaKI/stcoxem
*
* PARALLEL BOOTSTRAP: parallel() runs the replications in batch Statas started
* through stcoxem.jar (javacall); without the option no Java is used.
*
* DATA: must be -stset- (_t0 _t _d _st); counting-process data and left
* truncation supported; covariate effects varying with time via tvc()/texp().
*
* MODEL:  h(t | x, u_i) = u_i * h0_strat(t) * exp(x'beta + z'g * f(t))
*         u_i ~ Gamma(mean 1, variance theta), shared within shared()-group
*
* ALGORITHM (Klein 1992): E-step closed-form gamma-Poisson posterior
* moments from Hi=sum[H0(t)-H0(t0)]exp(x'b); M-step: offset log E[u_i] in
* an offset Cox partial likelihood (beta by Newton, Breslow baseline in one
* O(n) sweep per stratum), theta by a stable Newton step.
*
* LIMITATIONS: Breslow ties only; reported SEs are approximations except
* bootstrap; e(mem_est) is a lower bound.

program define stcoxem, eclass sortpreserve
    version 16.0
    * rev 51: hidden subcommand for stcoxem_p -- ln u at e(b), e(theta)
    if `"`1'"' == "_lnu" {
        gettoken sub 0 : 0
        LnU `0'
        exit
    }
    * hidden subcommand: one tvc() sweep at given coefficients (check R3)
    if `"`1'"' == "_tvcsweep" {
        gettoken sub 0 : 0
        TvcSweep `0'
        exit
    }
    * hidden subcommands of parallel(): the scheduler (called by the Mata code of
    * the main Stata) and one worker process
    if `"`1'"' == "_pboot" {
        gettoken sub 0 : 0
        ParBoot `0'
        exit
    }
    if `"`1'"' == "_pworker" {
        gettoken sub 0 : 0
        ParWorker `0'
        exit
    }
    if replay() {
        * rev 49: replay; rev 51 will post e(cmd)=stcox_fr (Path A), so a
        * stcoxem fit is also recognised by e(estimator)=="em". A model
        * without covariates (stcoxem, shared(id) ...) is estimated, as is
        * any call with -estimate- (stcox convention).
        local zero : copy local 0
        syntax [, ESTImate SHared(passthru) *]
        if "`estimate'" == "" & `"`shared'"' == "" {
            if "`e(cmd)'" != "stcoxem" & !("`e(cmd)'" == "stcox_fr" & "`e(estimator)'" == "em") {
                error 301
            }
            Display `zero'
            exit
        }
        local 0 : copy local zero
    }
    Estimate `0'
end


program define Estimate, eclass
    version 16.0
    local cmdline : copy local 0

    * rev 49: default=none -- an optional varlist left empty otherwise
    * means _all (stcoxem, shared(id) took every variable; test log 003758)
    syntax [varlist(default=none numeric fv)] [if] [in] , ///
        SHared(varname) ///
        [ STRata(varname) VCE(string) COXiter(integer 1) GENerate(name) ///
          MAXiter(integer -1) TOLerance(real 1e-8) LTOLerance(real 1e-7) noLOg DOTS ///
          ACCELerate(string) noAItken LEVEL(cilevel) noHR noHEADer noCOEF ///
          REPS(integer 50) BSSEED(integer -1) BSWarmstart PLci noPLse ///
          UFrailty(name) noLRtest ESTImate FORCEShared ///
          TVC(varlist numeric fv) TEXP(string asis) ///
          PARallel(string) FORCEParallel * ]

    * rev 49: display options (cformat() etc.) as in stcox
    _get_diopts diopts options, `options'
    if `"`options'"' != "" {
        local w : word 1 of `options'
        di as err `"option {bf:`w'} not allowed"'
        exit 198
    }

    * rev 54: default maxiter = c(maxiter), as stcox
    if `maxiter' < 0 local maxiter = c(maxiter)
    if `maxiter' < 1 {
        di as err "maxiter() must be a positive integer"
        exit 198
    }

    if "`log'" != "" & "`dots'" != "" {
        di as err "may not specify both nolog and dots"
        exit 198
    }

    * ---- tvc() and texp(), as stcox (default texp(_t)) ----
    local dotvc = ("`tvc'" != "")
    if `"`texp'"' != "" & !`dotvc' {
        di as err "may not specify option texp() without option tvc()"
        exit 198
    }
    if `dotvc' & `"`texp'"' == "" local texp _t

    * ---- must already be stset -----------------------------------------
    foreach v in _t0 _t _d _st {
        capture confirm variable `v'
        if _rc {
            di as err "data not stset; run -stset- (with -id()- for" ///
                " multiple-record data) before -stcoxem-"
            exit 119
        }
    }

    local xvars `varlist'

    * rev 47c: default is oim, as in stcox (rev 46-47b: robust; through rev 45: none)
    * rev 48: vce(cluster clustvar); abbreviations r/rob.., cl/clu.., boot..
    local clustvar
    gettoken vcetype vcearg : vce
    local vcearg = strtrim(`"`vcearg'"')
    local lt = length("`vcetype'")
    if `lt' == 0 local vcetype "oim"
    else if "`vcetype'" == substr("robust", 1, `lt') local vcetype "robust"
    else if `lt' >= 2 & "`vcetype'" == substr("cluster", 1, `lt') local vcetype "cluster"
    else if `lt' >= 4 & "`vcetype'" == substr("bootstrap", 1, `lt') local vcetype "bootstrap"
    if !inlist("`vcetype'", "none", "oim", "robust", "cluster", "bootstrap") {
        di as err "vce() must be oim, robust, cluster clustvar, none, or bootstrap"
        exit 198
    }
    if "`vcetype'" == "cluster" {
        if `"`vcearg'"' == "" {
            di as err "vce(cluster) requires a cluster variable"
            exit 198
        }
        unab clustvar : `vcearg', max(1)
    }
    else if `"`vcearg'"' != "" {
        di as err "vce(`vce') invalid"
        exit 198
    }
    local vce "`vcetype'"
    local vcemode = cond("`vce'"=="none", 0, cond("`vce'"=="oim", 1, cond(inlist("`vce'", "robust", "cluster"), 2, 3)))
    if "`vce'"=="bootstrap" & `reps' < 2 {
        di as err "reps() must be at least 2 for vce(bootstrap)"
        exit 198
    }

    * ---- parallel(): auto (also when empty) or the largest number of worker
    *      processes; only for the bootstrap, and on Windows unless
    *      forceparallel ----
    local dopar 0
    if `"`parallel'"' == "" & regexm(`"`cmdline'"', "[ ,]par[a-z]*\( *\)") local parallel auto
    if "`forceparallel'" != "" & `"`parallel'"' == "" local parallel auto
    if `"`parallel'"' != "" {
        if `"`parallel'"' != "auto" {
            capture confirm integer number `parallel'
            local parbad = _rc
            if !`parbad' {
                if `parallel' < 1 local parbad 1
            }
            if `parbad' {
                di as err "parallel() must be auto or a positive integer"
                exit 198
            }
        }
        if "`vce'" != "bootstrap" {
            di as txt "note: parallel() is used only with vce(bootstrap); option ignored."
        }
        else if c(os) != "Windows" & "`forceparallel'" == "" {
            di as txt "note: parallel() is ignored on this operating system; see option forceparallel."
        }
        else local dopar 1
    }

    * ---- weights: taken from -stset- ---------------------------------------
    local wtype : char _dta[st_wt]
    local wvar  : char _dta[st_wv]
    local wfull : char _dta[st_w]
    if "`wfull'" != "" & ("`wtype'" == "" | "`wvar'" == "") {
        di as err "could not read the weight from -stset- (st_w=`wfull')"
        exit 198
    }
    if "`wtype'" != "" & "`wtype'" != "pweight" {
        di as err "only pweights are allowed (data were -stset- with `wtype')"
        exit 101
    }
    tempvar wt
    if "`wtype'" == "pweight" {
        quietly gen double `wt' = `wvar'
        di as txt "(weights: pweight=`wvar' from -stset-)"
    }
    else {
        quietly gen byte `wt' = 1
    }

    * ---- sample ----------------------------------------------------------
    marksample touse
    quietly replace `touse' = 0 if _st != 1
    * rev 43: strok -- markout otherwise treats ANY string variable in its
    * varlist as missing, which zeroed out `touse' for a string strata()/shared().
    markout `touse' `shared' `strata' `clustvar' _t0 _t _d `wt', strok
    if `dotvc' {
        quietly fvrevar `tvc', list
        markout `touse' `r(varlist)'
    }
    quietly count if `touse'
    if r(N) == 0 {
        di as err "no observations"
        exit 2000
    }

    * rev 53: delayed entry / gaps with shared(): stcox's own check (498 unless
    * forceshared; with forceshared a warning)
    _st_err_sharedgaps "`shared'" "`forceshared'" "`touse'"

    * rev 56: at least two shared() groups (stcox's message and code; string
    * shared() too) and at least one failure (B1, B2)
    tempvar obsno
    quietly gen `c(obs_t)' `obsno' = _n if `touse'
    quietly summarize `obsno', meanonly
    local firstobs = r(min)
    capture assert `shared' == `shared'[`firstobs'] if `touse'
    if !_rc {
        di as smcl as err "{p}option {bf:shared()}: variable {bf:`shared'} must define more than one group{p_end}"
        exit 198
    }
    drop `obsno'
    quietly count if `touse' & _d == 1
    if r(N) == 0 {
        di as err "no failures"
        exit 498
    }

    * ---- factor-variable expansion --------------------------------------
    * xvars_full (fvexpand) and xvars_full_revar (fvrevar, DEFAULT mode) are
    * built from the same expression, one token per term in the same order.
    * rev 49: the full list (base levels included) is kept as the e(b)
    * stripe, as in stcox; `fitpos' holds the positions of the estimated
    * terms: those _ms_omit_info does not flag, as stcox (rev 56, B17: a b.
    * component alone does not mean that a term is not estimated).
    local K 0
    local fullnames
    local fitpos
    local xvars_expand
    local xvars_revar
    if "`xvars'" != "" {
        quietly fvexpand `xvars' if `touse'
        local xvars_full `r(varlist)'
        quietly fvrevar `xvars' if `touse'
        local xvars_full_revar `r(varlist)'
        local nfull       : word count `xvars_full'
        local nfull_revar : word count `xvars_full_revar'
        if `nfull' != `nfull_revar' {
            di as err "could not reliably match factor-variable names to" ///
                " estimated columns (this can happen with empty cells or" ///
                " unusual interactions). Please pre-generate dummy/interaction" ///
                " variables yourself (e.g. via -tabulate var, gen()- or" ///
                " -fvrevar-) and pass them as a plain numeric varlist instead."
            exit 198
        }
        local K `nfull'
        local fullnames `xvars_full'
        tempname bomit omit
        matrix `bomit' = J(1, `nfull', 0)
        matrix colnames `bomit' = `xvars_full'
        _ms_omit_info `bomit'
        matrix `omit' = r(omit)
        local plainvar
        forvalues i = 1/`nfull' {
            local v  : word `i' of `xvars_full'
            local rv : word `i' of `xvars_full_revar'
            if `omit'[1,`i'] == 0 {
                * 1 = variable, 0 = factor-variable term (B19: kept last)
                local plainvar `plainvar' `=(strpos("`v'", ".") == 0)'
                local xvars_expand `xvars_expand' `v'
                local xvars_revar  `xvars_revar'  `rv'
                local fitpos       `fitpos' `i'
            }
        }
    }
    local p : word count `xvars_revar'

    * ---- rev 49: collinear or constant covariates are omitted (o. in
    *      e(b)/e(V), "note: ... omitted because of collinearity", as stcox)
    *      instead of error 459 (rev 47b). Checked in Mata on centred,
    *      unit-length columns (_rmcoll works on uncentred data and flagged a
    *      covariate shifted by 1e6 as collinear with the constant). Mata
    *      returns the positions (within the fitted terms) in local collinpos.
    if `p' > 0 {
        local collinpos
        mata: stcoxem_collin("`xvars_revar'", "`touse'", "`plainvar'")
        if "`collinpos'" != "" {
            local keep_e
            local keep_r
            local keep_p
            forvalues j = 1/`p' {
                local nm : word `j' of `xvars_expand'
                local rv : word `j' of `xvars_revar'
                local fp : word `j' of `fitpos'
                local isin : list j in collinpos
                if `isin' {
                    local shown = ustrregexra("`nm'", "(?<=[0-9])bn?(?=\.)", "")
                    di as txt "note: `shown' omitted because of collinearity."
                    local oname
                    OmitName `nm'
                    local newfull
                    forvalues k = 1/`K' {
                        local w : word `k' of `fullnames'
                        if `k' == `fp' local w `oname'
                        local newfull `newfull' `w'
                    }
                    local fullnames `newfull'
                }
                else {
                    local keep_e `keep_e' `nm'
                    local keep_r `keep_r' `rv'
                    local keep_p `keep_p' `fp'
                }
            }
            local xvars_expand `keep_e'
            local xvars_revar  `keep_r'
            local fitpos       `keep_p'
            local p : word count `xvars_revar'
        }
    }

    * ---- tvc(): the same expansion and collinearity check for the tvc
    *      variables, separately from the main ones (z*f(t) is not collinear
    *      with x; a constant or collinear z is not identified) ----
    local Kq 0
    local q 0
    local tvcfull
    local tvcpos
    local tvc_revar
    local tvcfvar
    if `dotvc' {
        * fvrevar here, not in TvcSetup: its tempvars belong to the program
        * that calls fvrevar and would be dropped when TvcSetup returns
        quietly fvrevar `tvc' if `touse'
        TvcSetup `tvc', touse(`touse') revar(`r(varlist)')
        local Kq        `s_Kq'
        local tvcfull   `s_full'
        local tvcpos    `s_pos'
        local tvc_revar `s_revar'
        local q : word count `tvc_revar'
        * f() at each record's _t; it must be defined at every failure time
        tempvar tvcfvar
        quietly gen double `tvcfvar' = (`texp') if `touse'
        quietly count if `touse' & _d == 1 & missing(`tvcfvar')
        if r(N) > 0 {
            di as err "texp() evaluates to missing at one or more failure times"
            exit 459
        }
        quietly replace `tvcfvar' = 0 if `touse' & missing(`tvcfvar')
    }

    * ---- numeric group ids for shared() and strata() -------------------
    capture confirm numeric variable `shared'
    if _rc {
        tempvar sharedid
        quietly egen long `sharedid' = group(`shared') if `touse'
    }
    else local sharedid `shared'

    * ---- rev 48: vce(cluster): numeric cluster ids; every shared() group
    *      must lie within one cluster (as panels within clusters in xt) ----
    local clid
    if "`vce'" == "cluster" {
        tempvar clid
        quietly egen long `clid' = group(`clustvar') if `touse'
        local nestok 0
        local nclus 0
        mata: stcoxem_nested("`sharedid'", "`clid'", "`touse'")
        if !`nestok' {
            di as err "shared() groups are not nested within clusters"
            di as err "every group of `shared' must lie within one cluster of `clustvar'"
            exit 498
        }
        if `nclus' < 2 {
            di as err "vce(cluster `clustvar') requires at least 2 clusters"
            exit 459
        }
    }

    if "`strata'" != "" {
        * rev 42: ALWAYS remap to consecutive codes 1..S (the Mata code loops
        * s=1..S and selects strat==s).
        tempvar stratid
        quietly egen long `stratid' = group(`strata') if `touse'
        quietly summarize `stratid' if `touse'
        local S = r(max)
    }
    else {
        tempvar stratid
        quietly gen byte `stratid' = 1
        local S = 1
    }

    if "`log'" == "" & "`dots'" == "" local dolog 1
    else                              local dolog 0
    local dodots     = ("`dots'" != "")

    * ---- accelerate(): squarem (default), aitken, none; noaitken = none ---
    if "`accelerate'" != "" & "`aitken'" == "noaitken" & "`accelerate'" != "none" {
        di as err "may not combine noaitken with accelerate(`accelerate'')"
        exit 198
    }
    if "`accelerate'" == "" {
        local accelerate = cond("`aitken'"=="noaitken", "none", "squarem")
    }
    if !inlist("`accelerate'", "squarem", "aitken", "none") {
        di as err "accelerate() must be squarem, aitken, or none"
        exit 198
    }
    local accelmode = cond("`accelerate'"=="none", 0, cond("`accelerate'"=="aitken", 1, 2))
    local usebswarm  = ("`bswarmstart'" != "")

    * ---- plci(): profile-likelihood CI for theta ----
    local doplci = ("`plci'" != "")

    * ---- plse: default ON under vce(oim)/robust/cluster; noplse (declared
    *      noPLse fills local `plse' with "noplse", rev 37) switches it off.
    *      rev 49 (user decision 2026-11-26): OFF under vce(none) and
    *      vce(bootstrap) -- under bootstrap e(se_theta) is the bootstrap SE
    *      (rev 45-48: plse ran and replaced it) ----
    local doplse = cond(`vcemode' == 0 | `vcemode' == 3, 0, cond("`plse'" == "noplse", 0, 1))

    * ---- rev 50: LR test of theta=0 against plain Cox (as stcox_fr; off
    *      with nolrtest, stcox_fr's option) ----
    local dolrtest = ("`lrtest'" != "nolrtest")

    * ---- subject identifier for H0mean, from -stset-'s id() ----
    local stid : char _dta[st_id]
    if "`stid'" == "" {
        tempvar subjid
        quietly gen long `subjid' = _n if `touse'
        local nosubjid 1
    }
    else {
        capture confirm numeric variable `stid'
        if _rc {
            tempvar subjid
            quietly egen long `subjid' = group(`stid') if `touse'
        }
        else local subjid `stid'
        local nosubjid 0
    }

    * ---- optional new variables: per-record baseline hazard, generate(), and
    *      posterior mean frailty, ufrailty() (rev 34). rev 60 (B22): both names
    *      are checked first; the values are kept in tempvars, renamed at the
    *      end, so that an error or Break leaves no new variable behind ----
    local dogen = ("`generate'" != "")
    local doufrailty = ("`ufrailty'" != "")
    if `dogen' confirm new variable `generate'
    if `doufrailty' confirm new variable `ufrailty'
    if `dogen' & "`generate'" == "`ufrailty'" {
        di as err "generate() and ufrailty() must name different variables"
        exit 110
    }
    tempvar genvar ufvar
    quietly gen double `genvar' = .
    quietly gen double `ufvar' = .

    * ---- rev 49: Mata writes its results to stcoxem_b/stcoxem_V/stcoxem_Vmb
    *      (rev <=48: b and V, which overwrote any user matrices so named);
    *      drop leftovers of an interrupted run first ----
    foreach m in stcoxem_b stcoxem_V stcoxem_Vmb {
        capture matrix drop `m'
    }

    * ---- parallel(): job folder (par_dir stays empty if it cannot be used) ----
    local par_dir
    local par_cap 1
    local par_exe
    local par_pre
    if `dopar' {
        ParSetup `parallel'
    }
    * bootstrap replications run faster with one processor in Stata/MP; the
    * driver switches to it for the replications and back (0 = nothing to do)
    local bs_procs 0
    if `vcemode' == 3 & c(MP) {
        if c(processors) > 1 local bs_procs = c(processors)
    }
    if `"`par_dir'"' != "" | `bs_procs' local par_pre "capture noisily"

    * ================= hand off to Mata =================================
    * (captured if there is something to undo after an error or Break: the
    * processors setting, the workers and their folder)
    `par_pre' mata: stcoxem_driver( ///
        "`xvars_revar'", "`sharedid'", "`stratid'", "`wt'", "`touse'", "`subjid'", ///
        `S', `maxiter', `coxiter', `tolerance', `ltolerance', `dolog', `dodots', `accelmode', ///
        `vcemode', "`genvar'", `reps', `bsseed', `usebswarm', `doplci', `level', ///
        `doplse', "`ufvar'", "`clid'", `dolrtest', "`tvc_revar'", "`tvcfvar'")
    if "`par_pre'" != "" {
        local rc = _rc
        if `rc' {
            if `bs_procs' quietly set processors `bs_procs'
            if `"`par_dir'"' != "" ParStop `"`par_dir'"'
            exit `rc'
        }
    }

    * ---- copy r() at once: later commands overwrite it ----
    local rlist theta ll N_orig N_subj N_clust N_clust_vce H0mean iter converged ///
        mem_est_mb se_theta se_theta_profile theta_profile_nonconv theta_rise se_theta_naive ///
        schur_term theta_pl_lower theta_pl_upper theta_pl_nonconv aitken_theta_att ///
        aitken_theta_acc aitken_beta_att aitken_beta_acc squarem_att squarem_acc ///
        boot_reps boot_reps_used boot_reps_maxiter boot_reps_badtheta ///
        boot_reps_badbeta boot_avg_iter boot_reps_parallel boot_workers
    if `dolrtest' local rlist `rlist' ll_c ll_c_conv
    foreach s of local rlist {
        tempname R_`s'
        scalar `R_`s'' = r(`s')
    }
    if `"`par_dir'"' != "" ParStop `"`par_dir'"'
    tempname bfit Vfit Vmbfit
    local haveb 0
    local haveV 0
    local haveVmb 0
    if `p' + `q' > 0 {
        matrix `bfit' = stcoxem_b
        local haveb 1
    }
    capture confirm matrix stcoxem_V
    if !_rc {
        matrix `Vfit' = stcoxem_V
        local haveV 1
    }
    capture confirm matrix stcoxem_Vmb
    if !_rc {
        matrix `Vmbfit' = stcoxem_Vmb
        local haveVmb 1
    }
    foreach m in stcoxem_b stcoxem_V stcoxem_Vmb {
        capture matrix drop `m'
    }

    * rev 58 (B20): no bootstrap variance from fewer than two replications
    if `vcemode' == 3 {
        if `R_boot_reps_used' < 2 {
            di as err "insufficient bootstrap replications: " `R_boot_reps_used' ///
                " of " `R_boot_reps' " converged, at least 2 are needed"
            di as err "increase maxiter() (now `maxiter') or reps()"
            exit 498
        }
    }

    * ---- group information (records per shared() group, as stcox_fr) ----
    tempname g_N g_min g_max g_avg
    tempvar gT
    quietly bysort `touse' `sharedid': gen long `gT' = _N if _n == 1 & `touse'
    quietly summarize `gT' if `touse', meanonly
    scalar `g_N'   = r(N)
    scalar `g_min' = r(min)
    scalar `g_max' = r(max)
    scalar `g_avg' = r(mean)
    * subjects (stset id()) spread over several frailty groups -> warning, as stcox_fr
    local shwarn 0
    if "`stid'" != "" {
        tempvar dif
        quietly bysort `touse' `stid' (`sharedid'): gen byte `dif' = ///
            (`sharedid'[1] != `sharedid'[_N]) if `touse'
        quietly count if `dif' == 1
        if r(N) > 0 local shwarn 1
    }

    * ---- rev 49: e(b)/e(V) on the full stripe (base and omitted terms as
    *      0 columns, as stcox) ----
    tempname bF VF VmbF
    * tvc(): one stripe main: + tvc: (as stcox), tvc positions after the K main
    if `dotvc' {
        local eqnames
        foreach w of local fullnames {
            local eqnames `eqnames' main:`w'
        }
        foreach w of local tvcfull {
            local eqnames `eqnames' tvc:`w'
        }
        local fullnames `eqnames'
        foreach j of local tvcpos {
            local fitpos `fitpos' `=`K' + `j''
        }
        local K = `K' + `Kq'
        local p = `p' + `q'
    }
    if `K' > 0 {
        local bnarg = cond(`haveb', "`bfit'", "")
        local Vnarg = cond(`haveV', "`Vfit'", "")
        local Voarg = cond(`vcemode' >= 1, "`VF'", "")
        mata: stcoxem_expandbv("`bnarg'", "`Vnarg'", "`fitpos'", `K', "`bF'", "`Voarg'")
        matrix colnames `bF' = `fullnames'
        if `vcemode' >= 1 {
            matrix colnames `VF' = `fullnames'
            matrix rownames `VF' = `fullnames'
        }
        if `vcemode' == 2 {
            local Vnarg = cond(`haveVmb', "`Vmbfit'", "")
            mata: stcoxem_expandbv("", "`Vnarg'", "`fitpos'", `K', "`VmbF'", "`VmbF'")
            matrix colnames `VmbF' = `fullnames'
            matrix rownames `VmbF' = `fullnames'
        }
    }

    * ================= ereturn (layout of stcox, shared()) ================
    local Nobs = `R_N_orig'
    if `K' > 0 & `vcemode' >= 1 {
        ereturn post `bF' `VF', depname(_t) obs(`Nobs') esample(`touse') buildfvinfo ADDCONS
    }
    else if `K' > 0 {
        ereturn post `bF', depname(_t) obs(`Nobs') esample(`touse') buildfvinfo ADDCONS
    }
    else {
        ereturn post, obs(`Nobs') esample(`touse')
        ereturn local depvar "_t"
    }
    tempvar esamp
    quietly gen byte `esamp' = e(sample)

    * weights before signestimationsample (it signs the weight variable too)
    if "`wtype'" == "pweight" {
        ereturn local wtype "pweight"
        ereturn local wexp  "= `wvar'"
    }

    * -- macros as stcox_fr; e(cmd)="stcox_fr" (posted last, below) and
    *    e(cmd2)/e(predict)/e(estat_cmd) as stcox_fr (rev 51)
    ereturn local estimator "em"
    ereturn local shared    "`shared'"
    ereturn local method    "breslow"
    ereturn local ties      "breslow"
    ereturn local t0        "_t0"
    ereturn local vce       "`vce'"
    if `vcemode' == 2 ereturn local vcetype "Robust"
    if `vcemode' == 3 ereturn local vcetype "Bootstrap"
    ereturn hidden local crittype        "log likelihood"
    ereturn hidden local fr_title        "Gamma shared frailty"
    ereturn hidden local marginsprop     addcons
    ereturn hidden local marginsfootnote _multirecordcheck
    if "`strata'" != "" {
        ereturn local  strata   "`strata'"
        ereturn scalar N_strata = `S'
    }
    if `shwarn' ereturn local sh_warn sh_warn
    if `dotvc' {
        ereturn local tvc  "`tvc'"
        ereturn local texp `"`texp'"'
        * both equations as hazard ratios in _coef_table (D-T12)
        ereturn scalar k_eform = 2
    }

    * -- vce clusters (robust = clusters are the shared() groups)
    if `vcemode' == 2 {
        ereturn scalar N_clust = `R_N_clust_vce'
        if "`vce'" == "cluster" ereturn local clustvar "`clustvar'"
        else                    ereturn local clustvar "`shared'"
        if `K' > 0 ereturn matrix V_modelbased = `VmbF'
    }

    * -- Wald test of all coefficients and rank, as stcox_fr
    if `K' > 0 & `vcemode' >= 1 {
        ereturn local chi2type "Wald"
        tempname bW
        matrix `bW' = e(b)
        local wnames : colfullnames `bW'
        * tvc(): test needs [eq]name, not eq:name
        if `dotvc' {
            local wlist
            foreach w of local wnames {
                local w = "[" + subinstr("`w'", ":", "]", 1)
                local wlist `wlist' `w'
            }
            local wnames `wlist'
        }
        capture test `wnames'
        if !_rc {
            ereturn scalar chi2 = r(chi2)
            ereturn scalar df_m = r(df)
        }
        else {
            ereturn scalar chi2 = 0
            ereturn scalar df_m = 0
        }
        _post_vce_rank
    }
    else {
        ereturn scalar df_m = `p'
        ereturn scalar rank = `p'
    }

    * -- subjects, failures, time at risk (stcox's own routine; weighted
    *    under pweights, as stcox)
    st_hc `esamp'

    * -- groups
    ereturn scalar N_g   = `g_N'
    ereturn scalar g_min = `g_min'
    ereturn scalar g_avg = `g_avg'
    ereturn scalar g_max = `g_max'

    * -- theta and its SE: under vce(bootstrap) the bootstrap SE (rev 49);
    *    otherwise plse's profile SE when it ran and converged; missing when
    *    the fit stopped where ll still rises toward theta = 0 (no maximum
    *    there, so no curvature gives an SE); else the analytic Louis value
    *    (oim/robust/cluster)
    ereturn scalar theta = `R_theta'
    if `vcemode' == 3 {
        ereturn scalar se_theta = `R_se_theta'
        ereturn local  se_theta_source "bootstrap"
    }
    else if `vcemode' >= 1 {
        ereturn scalar se_theta_oim = `R_se_theta'
        local altsrc "oim"
        if `doplse' & !missing(`R_se_theta_profile') {
            ereturn scalar se_theta = `R_se_theta_profile'
            ereturn local  se_theta_source "plse"
        }
        else if `doplse' & `R_theta_rise' == 1 {
            ereturn scalar se_theta = .
            ereturn local  se_theta_source "none (log likelihood rises toward theta=0)"
        }
        else {
            ereturn scalar se_theta = `R_se_theta'
            if `doplse' ereturn local se_theta_source "`altsrc' (plse did not converge reliably)"
            else        ereturn local se_theta_source "`altsrc' (noplse)"
        }
    }
    ereturn scalar ll        = `R_ll'
    * rev 50: LR test of theta=0 (chibar2(01)), exactly as stcox_fr
    if `dolrtest' & !missing(`R_ll_c') {
        ereturn scalar ll_c   = `R_ll_c'
        ereturn scalar chi2_c = max(0, 2*(e(ll)-e(ll_c)))
        ereturn scalar p_c    = chi2tail(1, e(chi2_c))*0.5
        ereturn hidden scalar ll_c_conv = `R_ll_c_conv'
    }
    ereturn scalar converged = `R_converged'

    * -- stcoxem's own results
    ereturn scalar iter       = `R_iter'
    ereturn scalar H0mean     = `R_H0mean'
    ereturn scalar mem_est    = `R_mem_est_mb'
    ereturn scalar tolerance  = `tolerance'
    ereturn scalar ltolerance = `ltolerance'
    ereturn local  accelerate "`accelerate'"
    if `accelmode' == 1 {
        ereturn scalar aitken_theta_att = `R_aitken_theta_att'
        ereturn scalar aitken_theta_acc = `R_aitken_theta_acc'
        if `p' > 0 {
            ereturn scalar aitken_beta_att = `R_aitken_beta_att'
            ereturn scalar aitken_beta_acc = `R_aitken_beta_acc'
        }
    }
    else if `accelmode' == 2 {
        ereturn scalar squarem_att = `R_squarem_att'
        ereturn scalar squarem_acc = `R_squarem_acc'
    }
    if (`vcemode'==1 | `vcemode'==2) & `p' > 0 {
        ereturn scalar se_theta_naive = `R_se_theta_naive'
        ereturn scalar schur_term     = `R_schur_term'
    }
    if `doplci' {
        ereturn scalar theta_pl_lower   = `R_theta_pl_lower'
        ereturn scalar theta_pl_upper   = `R_theta_pl_upper'
        ereturn scalar theta_pl_nonconv = `R_theta_pl_nonconv'
        ereturn hidden scalar plci_level = `level'
    }
    if `doplse' {
        ereturn scalar se_theta_profile      = `R_se_theta_profile'
        ereturn scalar theta_profile_nonconv = `R_theta_profile_nonconv'
    }
    if `vcemode' == 3 {
        ereturn scalar N_reps             = `R_boot_reps_used'
        ereturn scalar boot_reps          = `R_boot_reps'
        ereturn scalar boot_reps_used     = `R_boot_reps_used'
        ereturn scalar boot_reps_maxiter  = `R_boot_reps_maxiter'
        ereturn scalar boot_reps_badtheta = `R_boot_reps_badtheta'
        ereturn scalar boot_reps_badbeta  = `R_boot_reps_badbeta'
        ereturn scalar boot_avg_iter      = `R_boot_avg_iter'
        if `"`par_dir'"' != "" {
            ereturn scalar boot_reps_parallel = `R_boot_reps_parallel'
            ereturn scalar boot_workers       = `R_boot_workers'
        }
        if !`usebswarm' ereturn local boot_start "cold"
        else            ereturn local boot_start "warm"
        tempname boot_theta_all boot_iter_all boot_outcome_all
        matrix `boot_theta_all'   = boot_theta_all
        matrix `boot_iter_all'    = boot_iter_all
        matrix `boot_outcome_all' = boot_outcome_all
        ereturn matrix boot_theta_all   = `boot_theta_all'
        ereturn matrix boot_iter_all    = `boot_iter_all'
        ereturn matrix boot_outcome_all = `boot_outcome_all'
        if `p' > 0 {
            tempname boot_beta_all
            matrix `boot_beta_all' = boot_beta_all
            if `dotvc' {
                local bbnames
                foreach w of local xvars_expand {
                    local bbnames `bbnames' main:`w'
                }
                foreach j of local tvcpos {
                    local w : word `j' of `tvcfull'
                    local bbnames `bbnames' tvc:`w'
                }
                matrix colnames `boot_beta_all' = `bbnames'
            }
            else matrix colnames `boot_beta_all' = `xvars_expand'
            ereturn matrix boot_beta_all = `boot_beta_all'
        }
    }

    * -- data signature (needed by stcox's predict, rev 51); variables as
    *    stcox_fr: _t _t0 _d, the covariates without operators, shared()
    local sigvars
    if "`xvars_expand'" != "" {
        unopvarlist `xvars_expand'
        local sigvars `r(varlist)'
    }
    if `dotvc' {
        quietly fvrevar `tvc', list
        local sigvars `sigvars' `r(varlist)'
    }
    local sigall _t _t0 _d `sigvars' `shared' `strata' `clustvar'
    local sigall : list uniq sigall
    signestimationsample `sigall'

    ereturn local cmdline `"stcoxem `cmdline'"'

    * -- rev 51: postestimation. Unweighted: stcox's own predict (Path A).
    *    Weighted: stcoxem_p (frailties from stcoxem; refit statistics on a
    *    plain-Cox view with offset ln u -- Path B)
    ereturn local estat_cmd "stcox_estat"
    if "`wtype'" == "pweight" | `dotvc' ereturn local predict "stcoxem_p"
    else                                 ereturn local predict "stcox_p"
    ereturn local cmd2      "stcox"
    ereturn local cmd       "stcox_fr"

    * -- rev 60 (B22): the new variables get their names now
    label variable `genvar' "record-level Breslow baseline cumulative hazard, stcoxem"
    label variable `ufvar' "record-level posterior mean frailty E[u|data] (shared() cluster), stcoxem"
    nobreak {
        if `dogen' rename `genvar' `generate'
        if `doufrailty' rename `ufvar' `ufrailty'
    }

    if `nosubjid' {
        di as txt "(no id() in -stset-: each record is treated as its own" ///
            " subject for e(H0mean) and e(N_sub))"
    }
    Display, level(`level') `hr' `header' `coef' `diopts'
end


* ---------------------------------------------------------------------
* rev 51: ln u (posterior-mean log frailty) at e(b) and e(theta), the EM
* fixed point at the fitted values, stored in a new double variable for
* e(sample). Used by stcoxem_p (predict after weighted fits): effects,
* atfrailty, and the offset of the plain-Cox view for refit statistics.
* Called as -stcoxem _lnu newvar-; leaves e() unchanged. Prints nothing but
* the non-convergence note, so stcoxem_p calls it without quietly (rev 57).
* ---------------------------------------------------------------------
program define LnU
    syntax newvarname
    if "`e(estimator)'" != "em" | "`e(cmd2)'" != "stcox" error 301
    if "`e(datasignature)'" != "" checkestimationsample
    tempvar touse xb gid sid wt
    quietly gen byte `touse' = e(sample)
    tempname bb
    local K 0
    capture matrix `bb' = e(b)
    if !_rc local K = colsof(`bb')
    * tvc(): xb = main equation, zg = tvc equation, f = texp() at _t
    local zg
    local fv
    if `"`e(tvc)'"' != "" {
        tempvar zg fv
        local eqs : coleq `bb'
        if `: list posof "main" in eqs' quietly _predict double `xb' if `touse', xb equation(main)
        else quietly gen double `xb' = 0 if `touse'
        quietly _predict double `zg' if `touse', xb equation(tvc)
        quietly gen double `fv' = (`e(texp)') if `touse'
        quietly replace `fv' = 0 if `touse' & missing(`fv')
    }
    else if `K' > 0 quietly _predict double `xb' if `touse', xb
    else            quietly gen double `xb' = 0 if `touse'
    quietly egen long `gid' = group(`e(shared)') if `touse'
    if "`e(strata)'" != "" quietly egen long `sid' = group(`e(strata)') if `touse'
    else                   quietly gen byte `sid' = 1 if `touse'
    if "`e(wtype)'" != "" quietly gen double `wt' `e(wexp)' if `touse'
    else                  quietly gen byte `wt' = 1 if `touse'
    quietly gen double `varlist' = .
    local lnu_conv 0
    local lnu_iter 0
    mata: stcoxem_lnu("`xb'", "`gid'", "`sid'", "`wt'", "`touse'", "`varlist'", ///
        "`zg'", "`fv'")
    if !`lnu_conv' {
        di as txt "(note: frailties at the estimates did not converge in" ///
            " `lnu_iter' iterations; predictions approximate)"
    }
end


* ---------------------------------------------------------------------
* rev 49: name of an omitted term: 1.drug -> 1o.drug, c.age -> co.age,
* x -> o.x, each #-component of an interaction alike.
* Returned in the caller's local oname.
* ---------------------------------------------------------------------
program define OmitName
    args term
    local out
    local rest `term'
    while "`rest'" != "" {
        gettoken c rest : rest, parse("#")
        if "`c'" == "#" {
            local out `out'#
            continue
        }
        * rev 56: a base component keeps its b., as stcox (1b.f#c.x -> 1b.f#co.x)
        if ustrregexm("`c'", "^[0-9]+b\.") & strpos("`term'", "#") {
            local out `out'`c'
            continue
        }
        if ustrregexm("`c'", "^([0-9]+)(?:bn|n)?\.(.+)") {
            local c = ustrregexs(1) + "o." + ustrregexs(2)
        }
        else if ustrregexm("`c'", "^c\.(.+)") {
            local c = "co." + ustrregexs(1)
        }
        else local c = "o.`c'"
        local out `out'`c'
    }
    c_local oname `out'
end


* ---------------------------------------------------------------------
* tvc(): factor-variable expansion and collinearity check of the tvc
* variables (same rules as the main varlist in Estimate). Returns in the
* caller's locals: s_Kq (terms on the tvc stripe), s_full (stripe names,
* omitted terms marked o.), s_pos (positions of the estimated terms),
* s_revar (their variables). revar(): fvrevar of the same varlist, run by
* the caller so that its temporary variables outlive TvcSetup.
* ---------------------------------------------------------------------
program define TvcSetup
    syntax varlist(numeric fv), touse(varname) revar(string)
    quietly fvexpand `varlist' if `touse'
    local full `r(varlist)'
    local full_revar `revar'
    local nfull       : word count `full'
    local nfull_revar : word count `full_revar'
    if `nfull' != `nfull_revar' {
        di as err "could not reliably match factor-variable names in tvc() to" ///
            " estimated columns; please pre-generate the dummy variables" ///
            " yourself and pass them as a plain numeric varlist instead."
        exit 198
    }
    tempname bomit omit
    matrix `bomit' = J(1, `nfull', 0)
    matrix colnames `bomit' = `full'
    _ms_omit_info `bomit'
    matrix `omit' = r(omit)
    local plainvar
    local expand
    local revar
    local pos
    forvalues i = 1/`nfull' {
        local v  : word `i' of `full'
        local rv : word `i' of `full_revar'
        if `omit'[1,`i'] == 0 {
            local plainvar `plainvar' `=(strpos("`v'", ".") == 0)'
            local expand `expand' `v'
            local revar  `revar'  `rv'
            local pos    `pos' `i'
        }
    }
    local q : word count `revar'
    if `q' > 0 {
        local collinpos
        mata: stcoxem_collin("`revar'", "`touse'", "`plainvar'")
        if "`collinpos'" != "" {
            local keep_r
            local keep_p
            forvalues j = 1/`q' {
                local nm : word `j' of `expand'
                local rv : word `j' of `revar'
                local fp : word `j' of `pos'
                local isin : list j in collinpos
                if `isin' {
                    local shown = ustrregexra("`nm'", "(?<=[0-9])bn?(?=\.)", "")
                    di as txt "note: `shown' omitted from the tvc equation because of collinearity."
                    local oname
                    OmitName `nm'
                    local newfull
                    forvalues k = 1/`nfull' {
                        local w : word `k' of `full'
                        if `k' == `fp' local w `oname'
                        local newfull `newfull' `w'
                    }
                    local full `newfull'
                }
                else {
                    local keep_r `keep_r' `rv'
                    local keep_p `keep_p' `fp'
                }
            }
            local revar `keep_r'
            local pos   `keep_p'
        }
    }
    if "`revar'" == "" {
        di as err "tvc(): no estimable tvc variables"
        exit 198
    }
    c_local s_Kq    `nfull'
    c_local s_full  `full'
    c_local s_pos   `pos'
    c_local s_revar `revar'
end


* ---------------------------------------------------------------------
* Hidden subcommand (check R3 of the tvc() design): one tvc() risk-set
* sweep on the stset data at the coefficients in b() (main then tvc
* columns) and the offset in offset(); wt() weights the records. Returns
* r(ll), r(score), r(info) and new variables <generate>A (sum of
* exp(z'g f) dL0), <generate>H0 (sum of dL0), <generate>B#, <generate>C#,
* <generate>S# (# = 1..p+q) for each record.
* ---------------------------------------------------------------------
program define TvcSweep, rclass
    version 16.0
    syntax [varlist(numeric default=none)] [if] [in], TVC(varlist numeric) ///
        B(name) WT(varname numeric) OFFset(varname numeric) GENerate(name) ///
        [ TEXP(string asis) STRata(varname numeric) ]
    marksample touse
    quietly replace `touse' = 0 if _st != 1
    markout `touse' `tvc' `wt' `offset' `strata' _t0 _t _d
    if `"`texp'"' == "" local texp _t
    tempvar fv sid
    quietly gen double `fv' = (`texp') if `touse'
    quietly count if `touse' & _d == 1 & missing(`fv')
    if r(N) > 0 {
        di as err "texp() evaluates to missing at one or more failure times"
        exit 459
    }
    quietly replace `fv' = 0 if `touse' & missing(`fv')
    if "`strata'" != "" quietly egen long `sid' = group(`strata') if `touse'
    else                quietly gen byte `sid' = 1 if `touse'
    local k = `: word count `varlist'' + `: word count `tvc''
    local outv `generate'A `generate'H0
    foreach s in B C S {
        forvalues j = 1/`k' {
            local outv `outv' `generate'`s'`j'
        }
    }
    foreach v of local outv {
        confirm new variable `v'
    }
    foreach v of local outv {
        quietly gen double `v' = .
    }
    tempname ll sc inf
    mata: stcoxem_tvcsweep("`varlist'", "`tvc'", "`fv'", "`sid'", "`wt'", ///
        "`offset'", "`touse'", "`b'", "`ll'", "`sc'", "`inf'", "`outv'")
    return scalar ll = `ll'
    return matrix score = `sc'
    return matrix info = `inf'
end

* ---------------------------------------------------------------------
* parallel(): ParSetup finds the number of processes and the Stata program and
* makes the job folder; it fills par_dir, par_cap and par_exe of the caller, or
* leaves par_dir empty after a note (then the replications run in this Stata).
* ---------------------------------------------------------------------
program define ParSetup
    args ask
    local serial "the replications run in this Stata."
    local sp_version
    local sp_cpus 1
    capture javacall StcoxemPar info, jars(stcoxem.jar)
    if _rc | "`sp_version'" != "1.0.0" {
        di as txt "note: parallel() needs Java and the file stcoxem.jar of this version of stcoxem; `serial'"
        exit
    }
    * at most 75% of the logical processors, at least 2 left free
    local cap = max(1, min(floor(0.75*`sp_cpus'), `sp_cpus' - 2))
    if "`ask'" != "auto" {
        if `ask' > `cap' {
            di as txt "note: parallel(`ask') lowered to `cap' (`sp_cpus' logical processors)."
        }
        local cap = min(`cap', `ask')
    }
    if `cap' < 2 {
        if "`ask'" != "1" di as txt "note: too few processors for parallel(); `serial'"
        exit
    }
    * the Stata program: same edition as this one
    local exe `"$STCOXEM_PAREXE"'
    if `"`exe'"' == "" {
        local sd = subinstr(c(sysdir_stata), char(92), "/", .)
        if substr(`"`sd'"', -1, 1) != "/" local sd `"`sd'/"'
        if c(MP) local ed "MP"
        else if c(SE) local ed "SE"
        else local ed = cond(c(stata_version) >= 17, "BE", "IC")
        if c(os) == "Windows" {
            local bit = cond(c(bit) == 64, "-64", "")
            local exe `"`sd'Stata`ed'`bit'.exe"'
        }
        else {
            local sfx = cond(inlist("`ed'", "IC", "BE"), "", "-" + lower("`ed'"))
            if c(os) == "MacOSX" local exe `"`sd'Stata`ed'.app/Contents/MacOS/stata`sfx'"'
            else                 local exe `"`sd'stata`sfx'"'
        }
    }
    capture confirm file `"`exe'"'
    if _rc {
        di as txt `"note: parallel(): Stata program `exe' not found; `serial'"'
        exit
    }
    * job folder with a copy of this ado-file for the workers
    capture quietly findfile stcoxem.ado
    if _rc {
        di as txt "note: parallel(): stcoxem.ado not found along the ado-path; `serial'"
        exit
    }
    local src `"`r(fn)'"'
    local sp_base = subinstr(c(tmpdir), char(92), "/", .)
    local sp_dir
    capture javacall StcoxemPar mkjob, jars(stcoxem.jar)
    if `"`sp_dir'"' != "" capture copy `"`src'"' `"`sp_dir'/stcoxem.ado"'
    if _rc | `"`sp_dir'"' == "" {
        di as txt "note: parallel(): no job folder could be made in the temporary folder; `serial'"
        if `"`sp_dir'"' != "" ParStop `"`sp_dir'"'
        exit
    }
    c_local par_dir `"`sp_dir'"'
    c_local par_cap `cap'
    c_local par_exe `"`exe'"'
end


* ParBoot: starts the workers and hands out the replications in order; returns
* when all are finished or no worker is left. The resample of a replication is
* drawn here, in order, so the draws are those of a run without parallel().
* Results stay in the job folder; stcoxem_par_run() reads them.
* Globals for tests: STCOXEM_PARLIMIT (at most so many replications are handed
* out), STCOXEM_PARINFO (if not empty: replaced by the scheduler's counts).
program define ParBoot
    args sp_dir G sp_reps sp_datamb showprog every sp_cap sp_exe
    local sp_flag = cond(c(os) != "Windows", "-b", cond(c(stata_version) >= 17, "/e /i", "/e"))
    local sp_beat 60
    local sp_limit 0
    if "$STCOXEM_PARLIMIT" != "" local sp_limit $STCOXEM_PARLIMIT
    local sp_n 0
    local sp_msg
    javacall StcoxemPar start, jars(stcoxem.jar)
    if `sp_n' == 0 {
        if `"`sp_msg'"' == "memory" local sp_msg "not enough free memory"
        if `showprog' di
        di as txt `"note: parallel(): no worker process started (`sp_msg'); the replications run in this Stata."'
        exit
    }
    local sp_wait 250
    local sp_drawn 0
    local done 0
    while 1 {
        javacall StcoxemPar poll, jars(stcoxem.jar)
        forvalues i = 1/`sp_new' {
            local ++done
            if `showprog' {
                di as txt "." _continue
                if mod(`done', `every') == 0 & `done' != `sp_reps' {
                    di as txt " " %3.0f 100*`done'/`sp_reps' "%" _continue
                }
            }
        }
        if `sp_fin' continue, break
        if `sp_want' > `sp_drawn' {
            mata: stcoxem_par_draw(st_local("sp_dir"), `G', `sp_drawn' + 1, `sp_want')
            local sp_drawn `sp_want'
        }
    }
    if "$STCOXEM_PARINFO" != "" global STCOXEM_PARINFO "`sp_stats'"
    if `done' < `sp_reps' {
        if `showprog' di
        di as txt "note: parallel(): " `sp_reps' - `done' " replications not finished by the worker processes; they run in this Stata."
    }
end


* ParWorker: one worker process (called by the do-file that stcoxem.jar writes)
program define ParWorker
    args dir w beat
    mata: stcoxem_par_worker(st_local("dir"), `w', `beat')
end


* ParStop: stop the workers, delete the job folder
program define ParStop
    args sp_dir
    nobreak {
        local sp_rc 0
        capture javacall StcoxemPar stop, jars(stcoxem.jar)
        if _rc | "`sp_rc'" != "0" {
            di as txt `"note: temporary folder `sp_dir' could not be deleted."'
        }
    }
end



* ---------------------------------------------------------------------
* rev 49: results display (also replay): stcox's header (st_hcd),
* _coef_table, theta row, LR test of theta=0 (once e(ll_c) exists, rev 50)
* and notes -- layout of stcox_fr's Display.
* ---------------------------------------------------------------------
program define Display
    syntax [, Level(cilevel) noHR noHEADer noCOEF *]
    _get_diopts diopts options, `options'
    if `"`options'"' != "" {
        local w : word 1 of `options'
        di as err `"option {bf:`w'} not allowed"'
        exit 198
    }

    if "`header'" == "" {
        di
        di as txt "Cox regression with Breslow method for ties, EM estimation"
        st_hcd
    }
    di
    if "`coef'" != "" exit

    * is there a coefficient vector with a variance matrix?
    tempname b V
    local K 0
    capture matrix `b' = e(b)
    if !_rc local K = colsof(`b')
    local hasV 0
    if `K' > 0 {
        capture matrix `V' = e(V)
        if !_rc {
            if rowsof(`V') > 0 local hasV 1
        }
    }

    local showpl = !missing(e(theta_pl_lower)) & !missing(e(theta_pl_upper)) & ///
        (e(plci_level) == `level')

    if `hasV' {
        * (_coef_table prints "(Std. err. adjusted for # clusters in x)"
        * itself from e(N_clust)/e(clustvar) -- test log 002322)
        if "`hr'" != "" {
            _coef_table, level(`level') plus `diopts'
        }
        else {
            _coef_table, level(`level') eform("Haz. ratio") plus `diopts'
        }
        if `"`s(width_col1)'"' != "" {
            local w1 = s(width_col1)
            local wrest = `s(width)' - `w1' - 1
        }
        else {
            local w1 13
            local wrest 64
        }
    }
    else if `K' == 0 {
        * rev 52: no covariates -- header row and the theta row only
        local w1 13
        local wrest 64
        di as txt "{hline `w1'}{c TT}{hline `wrest'}"
        di as txt %12s "_t" " {c |}"
        di as txt "{hline `w1'}{c +}{hline `wrest'}"
    }
    else {
        local w1 13
        local wrest 64
        local lbl = cond("`hr'" == "", "Haz. ratio", "Coefficient")
        di as txt "{hline `w1'}{c TT}{hline `wrest'}"
        di as txt %12s "_t" " {c |} " %10s "`lbl'" "   (no standard errors: vce(none))"
        di as txt "{hline `w1'}{c +}{hline `wrest'}"
        local bnames : colfullnames `b'
        * tvc(): equations main and tvc, each under its own heading
        local haseq = (`"`e(texp)'"' != "")
        if `haseq' {
            local bnames : colnames `b'
            local beqs   : coleq `b'
        }
        local lasteq
        tempname omit
        _ms_omit_info `b'
        matrix `omit' = r(omit)
        forvalues i = 1/`K' {
            local nm : word `i' of `bnames'
            if `haseq' {
                local eq : word `i' of `beqs'
                if "`eq'" != "`lasteq'" {
                    if "`lasteq'" != "" di as txt "{hline `w1'}{c +}{hline `wrest'}"
                    di as res %-12s abbrev("`eq'", 12) as txt " {c |}"
                    local lasteq `eq'
                }
            }
            * rev 56: not estimated = flagged by _ms_omit_info (B17)
            local isomit = ustrregexm("`nm'", "(^|#)([0-9]+b?|c)?o[A-Za-z0-9]*\.") & `omit'[1,`i']
            local isbase = !`isomit' & `omit'[1,`i']
            local show = cond("`hr'" == "", exp(`b'[1,`i']), `b'[1,`i'])
            if `isbase' {
                di as txt %12s abbrev("`nm'", 12) " {c |} " as res %10.0g `show' as txt "  (base)"
            }
            else if `isomit' {
                di as txt %12s abbrev("`nm'", 12) " {c |} " as res %10.0g `show' as txt "  (omitted)"
            }
            else {
                di as txt %12s abbrev("`nm'", 12) " {c |} " as res %10.0g `show'
            }
        }
        di as txt "{hline `w1'}{c +}{hline `wrest'}"
    }

    * theta row: estimate and SE as stcox_fr; profile-likelihood CI (plci)
    * in the CI columns
    local w1fmt = `w1' - 1
    di as txt %`w1fmt's "theta" " {c |}  " as res %9.0g e(theta) _c
    if !missing(e(se_theta)) di as res _s(2) %9.0g e(se_theta) _c
    else                     di _s(11) _c
    if `showpl' di as res _s(21) %9.0g e(theta_pl_lower) _s(3) %9.0g e(theta_pl_upper)
    else        di
    di as txt "{hline `w1'}{c BT}{hline `wrest'}"

    Footer, `hr' showpl(`showpl') level(`level')
end


program define Footer
    syntax [, noHR showpl(integer 0) level(cilevel)]
    * LR test of theta=0 (rev 50 posts e(ll_c), e(chi2_c), e(p_c)); as stcox_fr
    if "`e(ll_c)'" != "" {
        if ((e(chi2_c) > 0.005) & (e(chi2_c) < 1e4)) | (e(chi2_c) == 0) {
            local fmt "%8.2f"
        }
        else local fmt "%8.2e"
        local chi : di `fmt' e(chi2_c)
        local chi = trim("`chi'")
        di in smcl as txt "LR test of theta=0: " as txt ///
            "{help j_chibar##|_new:chibar2(01)} = " ///
            as res "`chi'" _col(56) as txt "Prob >= chibar2 = " ///
            as res %5.3f e(p_c)
    }
    di
    if `"`e(texp)'"' != "" {
        di as txt `"Note: Variables in tvc equation interacted with `e(texp)'."'
    }
    local type = cond("`hr'" == "", "hazard ratios", "coefficients")
    * rev 52: no coefficient notes for a model without covariates
    tempname bchk
    local Kf 0
    capture matrix `bchk' = e(b)
    if !_rc local Kf = colsof(`bchk')
    if `Kf' == 0 {
        if "`e(vce)'" == "bootstrap" {
            di as txt "Note: Bootstrap over the shared() groups, " ///
                as res e(boot_reps_used) as txt " of " as res e(boot_reps) ///
                as txt " replications used (`e(boot_start)' start)."
        }
    }
    else if "`e(vce)'" == "oim" {
        di as txt "Note: Standard errors of `type' allow for the estimation of theta" ///
            " (Louis)."
    }
    else if inlist("`e(vce)'", "robust", "cluster") {
        di as txt "Note: Robust standard errors of `type' are conditional on the" ///
            " frailties."
    }
    else if "`e(vce)'" == "bootstrap" {
        di as txt "Note: Bootstrap over the shared() groups, " ///
            as res e(boot_reps_used) as txt " of " as res e(boot_reps) ///
            as txt " replications used (`e(boot_start)' start)."
    }
    else di as txt "Note: No standard errors computed (vce(none))."
    local src "`e(se_theta_source)'"
    if "`src'" == "plse" {
        di as txt "Note: Standard error of theta from the profile likelihood."
    }
    else if substr("`src'", 1, 3) == "oim" {
        di as txt "Note: Standard error of theta from the observed information" ///
            " (Louis);"
        di as txt "      it is known to be too small, see help stcoxem."
    }
    else if substr("`src'", 1, 4) == "none" {
        di as txt "Note: No standard error of theta: the log likelihood still rises toward theta=0;"
        di as txt "      option plci gives a confidence interval for theta."
    }
    else if substr("`src'", 1, 9) == "bootstrap" {
        di as txt "Note: Standard error of theta from the bootstrap."
    }
    if `showpl' {
        di as txt "Note: `level'% CI of theta from the profile likelihood."
    }
    if "`e(strata)'" != "" {
        di as txt "Note: Stratified by " as res "`e(strata)'" as txt " (" ///
            as res e(N_strata) as txt " strata)."
    }
    if "`e(wtype)'" != "" {
        local wv = strtrim(substr("`e(wexp)'", 2, .))
        di as txt "Note: `e(wtype)' " as res "`wv'" as txt ///
            ": weight k counts a group as k copies."
    }
    if "`e(sh_warn)'" == "sh_warn" {
        di as txt "Warning: observations within subject belong to different" ///
            " frailty groups."
    }
    if "`e(ll_c_conv)'" == "0" {
        di as txt "Note: comparison Cox model (theta=0) did not converge;" ///
            " LR test approximate."
    }
    if missing(e(H0mean)) {
        di as txt "Note: e(H0mean) is missing: the baseline hazard at x=0 is" ///
            " out of range;"
        di as txt "      centre covariates near 0 (see help stcoxem)."
    }
    if e(converged) != 1 {
        di as err "Warning: convergence not achieved (" e(iter) " EM iterations)."
    }
end


* =====================================================================
*                              MATA CODE
* =====================================================================
mata:
mata set matastrict off

// ---------------------------------------------------------------------
// Map an arbitrary numeric id vector to consecutive group indices 1..G.
// ---------------------------------------------------------------------
// ---------------------------------------------------------------------
// Collinearity check (rev 47b): centre each column, scale to unit length,
// invsym() the cross-product (a correlation-type matrix); a zero diagonal
// marks a column that is constant or a linear combination of earlier
// columns (same keep-the-first rule as _rmcoll). Positions are returned in
// the caller's local collinpos.
// ---------------------------------------------------------------------
// rev 56 (B19): which of several collinear columns is kept: plain[j] = 1
// (a variable) before 0 (a factor-variable term), then the typed order, as
// stcox. The columns are put in that order and invsym() told to pivot in it
// (without an order it picks any pivot).
void stcoxem_collin(string scalar xvars, string scalar touse, string scalar plainvar)
{
    real matrix X, XX
    real colvector pv, o
    real rowvector dropd
    real rowvector nrm, nrm0, bad
    real scalar j
    string scalar out

    X    = st_data(., tokens(xvars), touse)
    nrm0 = sqrt(colsum(X:^2))
    X    = X :- mean(X)
    nrm  = sqrt(colsum(X:^2))
    // constant column: centred length is rounding noise of the raw length
    bad  = (nrm :<= 1e-12 :* (nrm0 :+ 1))
    for (j=1; j<=cols(X); j++) {
        if (!bad[j]) X[.,j] = X[.,j] / nrm[j]
        else         X[.,j] = J(rows(X), 1, 0)
    }
    XX = cross(X, X)
    pv = strtoreal(tokens(plainvar))'
    o  = order((-pv, (1::cols(X))), (1,2))
    XX = XX[o, o]
    dropd = J(1, cols(X), 0)
    dropd[o'] = (diagonal(invsym(XX, (1..cols(X)))) :== 0)'
    bad = bad :| dropd
    out = ""
    for (j=1; j<=cols(X); j++) {
        if (bad[j]) out = out + " " + strofreal(j)
    }
    st_local("collinpos", out)
}


// ---------------------------------------------------------------------
// rev 49: expand the fitted b (1 x p) and V (p x p) to the full e(b)
// stripe (K terms incl. base and omitted levels, zero there). pos holds
// the positions of the fitted terms; bn == "" or Vn == "" -> zeros.
// Vout == "" -> no V is written.
// ---------------------------------------------------------------------
void stcoxem_expandbv(string scalar bn, string scalar Vn, string scalar pos,
        real scalar K, string scalar bout, string scalar Vout)
{
    real rowvector ix, bF, b
    real matrix VF, V
    real scalar j, k

    ix = strtoreal(tokens(pos))
    bF = J(1, K, 0)
    if (bn != "") {
        b = st_matrix(bn)
        for (j=1; j<=cols(ix); j++) bF[ix[j]] = b[j]
    }
    st_matrix(bout, bF)
    if (Vout != "") {
        VF = J(K, K, 0)
        if (Vn != "") {
            V = st_matrix(Vn)
            for (j=1; j<=cols(ix); j++) {
                for (k=1; k<=cols(ix); k++) VF[ix[j], ix[k]] = V[j, k]
            }
        }
        st_matrix(Vout, VF)
    }
}


real vector stcoxem_group(real vector id, G)
{
    transmorphic A
    real scalar r, key, n
    real vector gidx

    A = asarray_create("real", 1)
    n = rows(id)
    gidx = J(n,1,.)
    G = 0
    for (r=1; r<=n; r++) {
        key = id[r]
        if (!asarray_contains(A,key)) {
            G++
            asarray(A, key, G)
        };
        gidx[r] = asarray(A, key)
    }
    return(gidx)
}

// ---------------------------------------------------------------------
// rev 48: are the shared() groups nested within the vce clusters?
// Sets the caller's locals nestok (1/0) and nclus (number of clusters).
// ---------------------------------------------------------------------
void stcoxem_nested(string scalar sharedvar, string scalar clusvar,
        string scalar touse)
{
    real vector g, c, cmap
    real scalar G, Gc, r, ok

    g = stcoxem_group(st_data(., sharedvar, touse), G)
    c = stcoxem_group(st_data(., clusvar, touse), Gc)
    cmap = J(G,1,.)
    ok = 1
    for (r=1; r<=rows(g); r++) {
        if (cmap[g[r]] == .) cmap[g[r]] = c[r]
        else if (cmap[g[r]] != c[r]) {
            ok = 0
            break
        }
    }
    st_local("nestok", strofreal(ok))
    st_local("nclus", strofreal(Gc))
}


// ---------------------------------------------------------------------
// Stable log(1+x) and stable log[Gamma(a+d)/Gamma(a)].
// ---------------------------------------------------------------------
real vector stcoxem_log1p(real vector x)
{
    real vector out, sm
    sm  = abs(x) :< 1e-4
    out = ln(1 :+ x)
    out = sm :* (x :- x:^2:/2 :+ x:^3:/3 :- x:^4:/4) :+ (1 :- sm) :* out
    return(out)
}

real vector stcoxem_lgammaratio(real vector d, real scalar a)
{
    // rev 47a: the asymptotic series (needed for large a, where
    // lngamma(a+d)-lngamma(a) cancels) assumes d small relative to a; with
    // recurrent events d can be large, so use it only where d^2 < a/1000.
    real vector asym, sel
    if (a > 1e4) {
        asym = d:*ln(a) :+ (d:*(d:-1)):/(2*a) :- (d:*(d:-1):*(2*d:-1)):/(12*a^2)
        sel  = (d:^2 :< a/1000)
        return( sel:*asym :+ (1:-sel):*(lngamma(a :+ d) :- lngamma(a)) )
    }
    else {
        return( lngamma(a :+ d) :- lngamma(a) )
    };
}

real scalar stcoxem_theta_step(real vector w1, real vector w2,
        real vector Wi, real scalar theta0, real scalar maxit, real scalar tol)
{
    real scalar theta, g, gp, mbar, it, step, a

    mbar = sum(Wi :* (w1 - w2)) / sum(Wi)
    theta = theta0
    for (it=1; it<=maxit; it++) {
        a = 1/theta
        if (a > 1e4) {
            g  = -1/(2*a) - 1/(12*a^2) + 1/(120*a^4) - 1 + mbar
            gp = -0.5 - 1/(6*a) + 1/(30*a^3)
        }
        else {
            g  = ln(theta) + digamma(a) - 1 + mbar
            gp = a - trigamma(a)*a^2
        };
        step = g/gp
        // rev 59 (B21): otherwise the halving below may never end
        if (step >= . | theta <= 1e-8 | theta > 1e6) return(.)
        while (theta - step <= 1e-8 | theta - step > 1e6) step = step/2
        theta = theta - step
        if (abs(step) < tol) break;
    }
    return(theta)
}


// ---------------------------------------------------------------------
// Aitken (Delta-squared) EM acceleration (accelerate(aitken)). Factored
// into its own flat function (rev 12) to avoid a Mata compiler "illegal
// arglist" load error from deep nesting. Untyped arguments are aliases
// written back to the caller. After two consecutive raw EM steps,
// extrapolate to the implied fixed point (guarded against tiny
// denominators and jumps > 20x the raw step), then reset the history.
// jumped (rev 21) = 1 if theta/beta were overwritten this call, so the
// caller can resync Hi/Di/H0diff/offset to the post-jump parameters.
// ---------------------------------------------------------------------
void stcoxem_aitken_update(real scalar useaitken, real scalar p,
        theta, beta, theta_h1, theta_h2, beta_h1, beta_h2,
        n_theta_att, n_theta_acc, n_beta_att, n_beta_acc, jumped)
{
    real scalar d1t, d2t, denomt, theta_acc, kk2, cand
    real vector d1b, d2b, denomb, beta_acc
    real scalar theta_before
    real vector beta_before

    jumped = 0
    if (!useaitken) return
    theta_before = theta
    if (p>0) beta_before = beta

    if (theta_h2 < .) {
        n_theta_att = n_theta_att + 1
        d1t    = theta - theta_h1
        d2t    = theta_h1 - theta_h2
        denomt = d1t - d2t
        // rev 55: only a contracting sequence (|d1/d2| < 1)
        if (abs(denomt) > 1e-10 & abs(d1t) < abs(d2t)) {
            theta_acc = theta - d1t^2/denomt
            if (theta_acc > 1e-6 & theta_acc < 1e6 & abs(theta_acc-theta) < 20*abs(d1t)+1e-8) {
                theta = theta_acc
                n_theta_acc = n_theta_acc + 1
            }
        }
        if (p>0) {
            d1b = beta - beta_h1
            d2b = beta_h1 - beta_h2
            denomb = d1b - d2b
            beta_acc = beta
            for (kk2=1; kk2<=p; kk2++) {
                n_beta_att = n_beta_att + 1
                if (abs(denomb[kk2]) > 1e-10 & abs(d1b[kk2]) < abs(d2b[kk2])) {
                    cand = beta[kk2] - d1b[kk2]^2/denomb[kk2]
                    if (abs(cand-beta[kk2]) < 20*abs(d1b[kk2])+1e-8) {
                        beta_acc[kk2] = cand
                        n_beta_acc = n_beta_acc + 1
                    }
                }
            }
            beta = beta_acc
        }
        theta_h1 = .
        theta_h2 = .
        if (p>0) {
            beta_h1 = J(p,1,.)
            beta_h2 = J(p,1,.)
        }
    }
    else {
        theta_h2 = theta_h1
        theta_h1 = theta
        if (p>0) {
            beta_h2 = beta_h1
            beta_h1 = beta
        }
    }

    if (theta != theta_before) jumped = 1
    if (p>0) {
        if (any(beta :!= beta_before)) jumped = 1
    }
}


// ---------------------------------------------------------------------
// SQUAREM (Varadhan & Roland 2008) EM acceleration -- default since
// rev 25. Same 3-point raw-iterate history and reset-after-jump cadence
// as Aitken, but extrapolates the full (theta,beta) vector jointly with
// one scalar step length: with x0,x1,x2 the three iterates,
//     r = x1-x0, v = (x2-x1)-r, alpha = -sqrt(r'r / v'v),
//     x_new = x0 - 2*alpha*r + alpha^2*v.
// alpha is floored at -1 (never weaker than plain EM) and capped at -100;
// jumps larger than 20x the raw step, or with theta outside (1e-6,1e6),
// are rejected. Plain (unscaled) SQUAREM does not account for beta and
// theta being on different scales.
// ---------------------------------------------------------------------
void stcoxem_squarem_update(real scalar accelmode, real scalar p,
        theta, beta, theta_h1, theta_h2, beta_h1, beta_h2,
        n_att, n_acc, jumped)
{
    real scalar theta_before, sqnorm_r, sqnorm_v, alpha, rawnorm, jumpnorm, theta_new
    real vector beta_before, x0v, x1v, x2v, rvec, vvec, xnewv, beta_new

    jumped = 0
    if (accelmode != 2) return
    theta_before = theta
    if (p>0) beta_before = beta

    if (theta_h2 < .) {
        n_att = n_att + 1

        x0v = (p>0 ? (theta_h2 \ beta_h2) : theta_h2)
        x1v = (p>0 ? (theta_h1 \ beta_h1) : theta_h1)
        x2v = (p>0 ? (theta    \ beta   ) : theta)

        rvec = x1v - x0v
        vvec = (x2v - x1v) - rvec
        sqnorm_r = sum(rvec:^2)
        sqnorm_v = sum(vvec:^2)

        if (sqnorm_v > 1e-14) {
            alpha = -sqrt(sqnorm_r/sqnorm_v)
            if (alpha > -1)   alpha = -1
            if (alpha < -100) alpha = -100

            xnewv = x0v - 2*alpha*rvec + alpha^2*vvec
            theta_new = xnewv[1]
            rawnorm  = sqrt(sqnorm_r)
            jumpnorm = sqrt(sum((xnewv-x2v):^2))

            if (theta_new > 1e-6 & theta_new < 1e6 & jumpnorm < 20*rawnorm+1e-8) {
                theta = theta_new
                if (p>0) {
                    beta_new = xnewv[2::(p+1)]
                    beta = beta_new
                }
                n_acc = n_acc + 1
            }
        }

        theta_h1 = .
        theta_h2 = .
        if (p>0) {
            beta_h1 = J(p,1,.)
            beta_h2 = J(p,1,.)
        }
    }
    else {
        theta_h2 = theta_h1
        theta_h1 = theta
        if (p>0) {
            beta_h2 = beta_h1
            beta_h1 = beta
        }
    }

    if (theta != theta_before) jumped = 1
    if (p>0) {
        if (any(beta :!= beta_before)) jumped = 1
    }
}


// ---------------------------------------------------------------------
// Step-function lookup: given breakpoints bvals (sorted ascending) with
// cumulative values bcum, return for each query point (supplied already
// SORTED via qorder/qvals_sorted) the cumulative value at the largest
// breakpoint <= the query value (0 if none). O(n+m) via merge.
// ---------------------------------------------------------------------
real vector stcoxem_steplookup(real vector qorder, real vector qvals_sorted,
        real vector bvals, real vector bcum)
{
    real scalar n, m, k, bp
    real vector out

    n = rows(qorder)
    m = rows(bvals)
    out = J(n,1,0)
    bp = 0
    for (k=1; k<=n; k++) {
        while (bp < m) {
            if (bvals[bp+1] <= qvals_sorted[k]) bp++
            else break;
        }
        out[qorder[k]] = (bp>0 ? bcum[bp] : 0)
    }
    return(out)
}


// ---------------------------------------------------------------------
// One O(n) risk-set sweep over a SINGLE stratum's rows (entry/exit
// two-pointer algorithm; left truncation via t0; Breslow ties). Given
// eta = X*beta + offset, returns:
//   score, info    : Cox partial-likelihood score (p x1), information (p x p)
//   pl_ll          : this stratum's partial log-likelihood
//   rowH0diff      : n x1, [H0(t_i) - H0(t0_i)] per row
//   rowDbar1       : n x p, [cumDbar1(t_i) - cumDbar1(t0_i)], where
//                    cumDbar1(t) = running sum over event times of
//                    [D_tau/S0(tau)]*Sbar1(tau) (delta-method Louis/robust)
//   rowSbar1       : n x p, risk-set-average covariate at record i's own
//                    event time (0 for non-event rows) (Lin-Wei residual)
// rowDbar1/rowSbar1 only computed when needsens!=0 (and p>0).
// ---------------------------------------------------------------------
void stcoxem_stratum_pass(
        real matrix X, real vector t0, real vector t, real vector d,
        real vector wt, real vector eta, real scalar needsens,
        score, info, real scalar pl_ll, rowH0diff, rowDbar1, rowSbar1)
{
    real scalar n, p, i, j, k, m, ep, tau, devents, S0
    real vector r, order_entry, order_exit, S1, xevents, Sbar1
    real matrix S2, xx
    real vector evtimes, incr, cumincr
    real matrix incrV, cumincrV
    real scalar nev, etaevents, idx, maxev, mm, jj
    real scalar dosens, nrisk

    n = rows(t)
    p = cols(X)
    r = wt :* exp(eta)
    dosens = (needsens != 0 & p > 0)

    // rev 47a: Mata's order() breaks ties randomly (different permutation on
    // every call), which changed the summation order of S0/S1/S2 between
    // identical calls -> row number as tie-breaker makes the sweep
    // deterministic.
    order_entry = order((t0, (1::n)), (1,2))
    order_exit  = order((t,  (1::n)), (1,2))
    nrisk = 0

    score = J(p,1,0)
    info  = J(p,p,0)
    pl_ll = 0

    S0 = 0
    S1 = J(p,1,0)
    S2 = J(p,p,0)

    maxev   = n
    evtimes = J(maxev,1,.)
    incr    = J(maxev,1,.)
    if (dosens) {
        incrV    = J(maxev,p,.)
        rowSbar1 = J(n,p,0)
    };
    nev     = 0

    ep = 1
    i  = 1
    while (i <= n) {
        idx = order_exit[i]
        tau = t[idx]

        // ---- Step A: add newly at-risk rows (t0 < tau) ----
        while (ep <= n) {
            if (t0[order_entry[ep]] < tau) {
                j = order_entry[ep]
                S0 = S0 + r[j]
                S1 = S1 + r[j]*X[j,.]'
                xx = X[j,.]'*X[j,.]
                S2 = S2 + r[j]*xx
                nrisk++
                ep++
            }
            else break;
        }

        // ---- Step B: gather the block of rows exiting exactly at tau ----
        k = i
        devents   = 0
        xevents   = J(p,1,0)
        etaevents = 0
        while (k <= n) {
            if (t[order_exit[k]] == tau) {
                j = order_exit[k]
                if (d[j] == 1) {
                    devents   = devents + wt[j]
                    xevents   = xevents + wt[j]*X[j,.]'
                    etaevents = etaevents + wt[j]*eta[j]
                };
                k++
            }
            else break;
        }

        // ---- Step C: Breslow increment + score/info/ll ----
        if (devents > 0) {
            nev++
            evtimes[nev] = tau
            incr[nev]    = devents / S0
            Sbar1 = S1 / S0
            if (dosens) {
                incrV[nev,.] = incr[nev] * Sbar1'
                for (mm=i; mm<k; mm++) {
                    jj = order_exit[mm]
                    if (d[jj] == 1) rowSbar1[jj,.] = Sbar1';
                }
            };
            score = score + xevents - devents*Sbar1
            info  = info  + devents*( S2/S0 - Sbar1*Sbar1' )
            pl_ll = pl_ll + etaevents - devents*ln(S0)
        };

        // ---- Step D: remove the block that exits at tau ----
        for (m=i; m<k; m++) {
            j = order_exit[m]
            S0 = S0 - r[j]
            S1 = S1 - r[j]*X[j,.]'
            xx = X[j,.]'*X[j,.]
            S2 = S2 - r[j]*xx
            nrisk--
        }
        // rev 47a: risk set empty -> reset to exact zero (drop the rounding
        // residue of the add-then-subtract running sums)
        if (nrisk == 0) {
            S0 = 0
            S1 = J(p,1,0)
            S2 = J(p,p,0)
        };

        i = k
    }

    // rev 56 (B18): no failures in this stratum: no baseline hazard (nev = 0
    // makes 1::nev the vector (1\0), a subscript error)
    if (nev == 0) {
        rowH0diff = J(n,1,0)
        rowDbar1  = J(n,(dosens ? p : 0),0)
        if (!dosens) rowSbar1 = J(n,0,0)
        return
    }

    evtimes = evtimes[1::nev]
    incr    = incr[1::nev]
    cumincr = runningsum(incr)

    rowH0diff = stcoxem_steplookup(order_exit, t[order_exit], evtimes, cumincr) -
                stcoxem_steplookup(order_entry, t0[order_entry], evtimes, cumincr)

    if (dosens) {
        incrV    = incrV[1::nev,.]
        // runningsum() only accepts a vector: cumulate column by column
        cumincrV = J(nev,p,.)
        real scalar col
        for (col=1; col<=p; col++) {
            cumincrV[.,col] = runningsum(incrV[.,col])
        }
        rowDbar1 = J(n,p,0)
        for (col=1; col<=p; col++) {
            rowDbar1[.,col] = stcoxem_steplookup(order_exit, t[order_exit], evtimes, cumincrV[.,col]) -
                              stcoxem_steplookup(order_entry, t0[order_entry], evtimes, cumincrV[.,col])
        }
    }
    else {
        rowDbar1 = J(n,0,0)
        rowSbar1 = J(n,0,0)
    };
}


// ---------------------------------------------------------------------
// tvc(): risk-set sweep of ONE stratum. Model at a failure time tau:
//   eta_j(tau) = xm_j'bm + z_j'g f(tau) + off_j,  xt_j(tau) = (xm_j, z_j f(tau))
// Risk set (t0 < tau <= t) kept as an index set (O(1) add and remove);
// S0, S1, S2 are summed afresh over it at each failure time (Breslow ties).
// fv holds f(t_j) per record; f(tau) is read from a record failing at tau.
// Outputs (k = pm + q coefficients):
//   score (k x 1), info (k x k), pl_ll  partial likelihood pieces
//   rowA     n x 1: sum over failure times in the record's own (t0, t] of
//            exp(z_j'g f) dL0        (so Hrow_j = exp(xm_j'bm) rowA_j)
//   rowAref  n x 1: the same sum with zref in place of z_j (baseline at
//            z = zref on the scale of Z; zref = 0 -> pure sum of dL0)
//   rowB, rowC, rowSbar1 (only if needsens != 0, else n x 0):
//            sum exp(z_j'g f) dL0 xt_j(tau), sum exp(z_j'g f) dL0 xbar(tau),
//            xbar at the record's own failure time (0 for non-failures)
// ---------------------------------------------------------------------
void stcoxem_stratum_pass_tvc(
        real matrix Xm, real matrix Z, real vector fv,
        real vector t0, real vector t, real vector d, real vector wt,
        real vector bm, real vector g, real vector off,
        real scalar needsens, real rowvector zref,
        score, info, real scalar pl_ll, rowA, rowAref, rowB, rowC, rowSbar1)
{
    real scalar n, pm, q, k, i, kk, j, m, ep, tau, f, devents, cnt, S0, dL0
    real scalar last, slot, cref
    real vector order_entry, order_exit, pos, lst, idx, fidx, eta, w, e
    real vector xbar, xevents, etaf
    real matrix XT, XF, S2

    n  = rows(t)
    pm = cols(Xm)
    q  = cols(Z)
    k  = pm + q
    order_entry = order((t0, (1::n)), (1,2))
    order_exit  = order((t,  (1::n)), (1,2))
    pos = J(n,1,0)
    lst = J(n,1,0)
    cnt = 0

    score   = J(k,1,0)
    info    = J(k,k,0)
    pl_ll   = 0
    rowA    = J(n,1,0)
    rowAref = J(n,1,0)
    if (needsens) {
        rowB     = J(n,k,0)
        rowC     = J(n,k,0)
        rowSbar1 = J(n,k,0)
    }
    else {
        rowB     = J(n,0,0)
        rowC     = J(n,0,0)
        rowSbar1 = J(n,0,0)
    }

    ep = 1
    i  = 1
    while (i <= n) {
        tau = t[order_exit[i]]

        // ---- add records with t0 < tau ----
        while (ep <= n) {
            j = order_entry[ep]
            if (t0[j] < tau) {
                cnt++
                lst[cnt] = j
                pos[j]   = cnt
                ep++
            }
            else break
        }

        // ---- block of records exiting at tau, and its failures ----
        kk = i
        while (kk <= n) {
            if (t[order_exit[kk]] == tau) kk++
            else break
        }
        fidx = J(0,1,.)
        for (m=i; m<kk; m++) {
            j = order_exit[m]
            if (d[j] == 1) fidx = fidx \ j
        }

        // ---- failure time: sums over the risk set ----
        if (rows(fidx) > 0) {
            f    = fv[fidx[1]]
            idx  = lst[|1 \ cnt|]
            XT   = (Xm[idx,.], f*Z[idx,.])
            eta  = (pm>0 ? Xm[idx,.]*bm : J(cnt,1,0)) + f*(Z[idx,.]*g) + off[idx]
            w    = wt[idx] :* exp(eta)
            S0   = sum(w)
            xbar = cross(XT, w) / S0
            S2   = cross(XT, w, XT)
            XF   = (Xm[fidx,.], f*Z[fidx,.])
            etaf = (pm>0 ? Xm[fidx,.]*bm : J(rows(fidx),1,0)) + f*(Z[fidx,.]*g) + off[fidx]
            devents = sum(wt[fidx])
            xevents = cross(XF, wt[fidx])
            score = score + xevents - devents*xbar
            info  = info  + devents*(S2/S0 - xbar*xbar')
            pl_ll = pl_ll + sum(wt[fidx] :* etaf) - devents*ln(S0)
            dL0   = devents / S0
            e     = exp(f*(Z[idx,.]*g)) * dL0
            rowA[idx] = rowA[idx] + e
            cref  = exp(f*(zref*g)) * dL0
            rowAref[idx] = rowAref[idx] :+ cref
            if (needsens) {
                rowB[idx,.] = rowB[idx,.] + e :* XT
                rowC[idx,.] = rowC[idx,.] + e * xbar'
                rowSbar1[fidx,.] = J(rows(fidx),1,xbar')
            }
        }

        // ---- remove the block (swap with the last element) ----
        for (m=i; m<kk; m++) {
            j    = order_exit[m]
            slot = pos[j]
            last = lst[cnt]
            lst[slot] = last
            pos[last] = slot
            lst[cnt]  = 0
            pos[j]    = 0
            cnt--
        }
        i = kk
    }
}


// ---------------------------------------------------------------------
// tvc(): sweep over all strata. X layout under tvc: (Xm, Z, f) -- pm main
// columns, q = cols(zbar) tvc columns (centred at zbar), then f(t_j);
// p = pm + q coefficients, beta = (bm \ g). Aref_all is the baseline at the
// original z = 0 (zref = -zbar), still at the centred Xm = 0.
// ---------------------------------------------------------------------
void stcoxem_tvc_pass_all(real matrix X, real scalar p, real rowvector zbar,
        real vector t0, real vector t, real vector d, real vector wt,
        real vector beta, real vector offset, transmorphic strat_rows,
        real scalar S, real scalar needsens,
        score, info, pl_total, A_all, Aref_all, B_all, C_all, Sb_all)
{
    real scalar q, pm, N, s, pl_s
    real vector ridx, bm, g, fv, sc_s, A_s, Ar_s
    real matrix Xm, Z, in_s, B_s, C_s, Sb_s

    q  = cols(zbar)
    pm = p - q
    N  = rows(t)
    Xm = (pm>0 ? X[|1,1 \ N,pm|] : J(N,0,.))
    Z  = X[|1,pm+1 \ N,p|]
    fv = X[.,p+1]
    bm = (pm>0 ? beta[|1 \ pm|] : J(0,1,.))
    g  = beta[|pm+1 \ p|]

    score    = J(p,1,0)
    info     = J(p,p,0)
    pl_total = 0
    A_all    = J(N,1,0)
    Aref_all = J(N,1,0)
    B_all    = J(N,(needsens ? p : 0),0)
    C_all    = J(N,(needsens ? p : 0),0)
    Sb_all   = J(N,(needsens ? p : 0),0)
    for (s=1; s<=S; s++) {
        ridx = asarray(strat_rows, s)
        if (rows(ridx)==0) continue
        stcoxem_stratum_pass_tvc(Xm[ridx,.], Z[ridx,.], fv[ridx], t0[ridx],
            t[ridx], d[ridx], wt[ridx], bm, g, offset[ridx], needsens, -zbar,
            sc_s, in_s, pl_s, A_s, Ar_s, B_s, C_s, Sb_s)
        score    = score + sc_s
        info     = info + in_s
        pl_total = pl_total + pl_s
        A_all[ridx]    = A_s
        Aref_all[ridx] = Ar_s
        if (needsens) {
            B_all[ridx,.]  = B_s
            C_all[ridx,.]  = C_s
            Sb_all[ridx,.] = Sb_s
        }
    }
}


// ---------------------------------------------------------------------
// One sweep over all strata at (beta, offset), used by stcoxem_em_core.
// q = cols(zbar) = 0: exactly the 1.0.1 computation (eta = X*beta + offset,
// stcoxem_stratum_pass per stratum; H0out = baseline increments at the
// centred x = 0, Hrow = H0out * exp(X*beta)). q > 0: the tvc sweep; H0out =
// baseline at centred xm = 0 and original z = 0, Hrow = exp(xm'bm) * A.
// Hrow is computed only if wantH != 0.
// ---------------------------------------------------------------------
void stcoxem_allpass(real matrix X, real scalar p, real rowvector zbar,
        real vector t0, real vector t, real vector d, real vector wt,
        real vector beta, real vector offset, transmorphic strat_rows,
        real scalar S, real scalar wantH,
        scoretot, infotot, pl_total, H0out, Hrow)
{
    real scalar N, s, pl_s, pm
    real vector etafull, ridx, score_s, H0_s, A_t
    real matrix Xs, info_s, rD_s, rS_s, B_t, C_t, Sb_t

    N = rows(t)
    if (cols(zbar) > 0) {
        stcoxem_tvc_pass_all(X, p, zbar, t0, t, d, wt, beta, offset,
            strat_rows, S, 0, scoretot, infotot, pl_total, A_t, H0out, B_t, C_t, Sb_t)
        if (wantH) {
            pm = p - cols(zbar)
            if (pm>0) Hrow = A_t :* exp(X[|1,1 \ N,pm|]*beta[|1 \ pm|])
            else      Hrow = A_t
        }
        return
    }

    if (p>0) etafull = X*beta :+ offset
    else     etafull = offset
    scoretot = J(p,1,0)
    infotot  = J(p,p,0)
    pl_total = 0
    H0out    = J(N,1,0)
    for (s=1; s<=S; s++) {
        ridx = asarray(strat_rows, s)
        if (rows(ridx)==0) continue
        Xs = (p>0 ? X[ridx,.] : J(rows(ridx),0,.))
        stcoxem_stratum_pass(Xs, t0[ridx], t[ridx], d[ridx], wt[ridx], etafull[ridx], 0,
            score_s, info_s, pl_s, H0_s, rD_s, rS_s)
        if (p>0) {
            scoretot = scoretot + score_s
            infotot  = infotot  + info_s
        }
        H0out[ridx] = H0_s
        pl_total = pl_total + pl_s
    }
    if (wantH) {
        if (p>0) Hrow = H0out :* exp(X*beta)
        else     Hrow = H0out
    }
}


// ---------------------------------------------------------------------
// Hidden subcommand _tvcsweep (independent-reference check R3): one tvc
// sweep on raw (uncentred) data at given (b, g) and offset; zref = 0, so
// Aref is the pure sum of Breslow increments.
// ---------------------------------------------------------------------
void stcoxem_tvcsweep(string scalar xvars, string scalar tvcvars,
        string scalar fvar, string scalar stratvar, string scalar wtvar,
        string scalar offvar, string scalar touse, string scalar bname,
        string scalar llname, string scalar scname, string scalar inname,
        string scalar outvars)
{
    real matrix X, Z, B_all, C_all, Sb_all
    real vector t0, t, d, wt, off, strat, beta, A_all, H0_all, sc
    real matrix inf
    real scalar S, s, p, q, pl
    string rowvector ov
    transmorphic strat_rows

    t0    = st_data(., "_t0", touse)
    t     = st_data(., "_t",  touse)
    d     = st_data(., "_d",  touse)
    wt    = st_data(., wtvar, touse)
    off   = st_data(., offvar, touse)
    strat = st_data(., stratvar, touse)
    Z     = st_data(., tokens(tvcvars), touse)
    if (strtrim(xvars) != "") X = st_data(., tokens(xvars), touse)
    else                      X = J(rows(t),0,.)
    q = cols(Z)
    p = cols(X) + q
    beta = st_matrix(bname)'
    if (rows(beta) != p) {
        errprintf("b() must have %g columns\n", p)
        exit(503)
    }
    S = max(strat)
    strat_rows = asarray_create("real", 1)
    for (s=1; s<=S; s++) {
        asarray(strat_rows, s, selectindex(strat:==s))
    }
    stcoxem_tvc_pass_all((X, Z, st_data(., fvar, touse)), p, J(1,q,0),
        t0, t, d, wt, beta, off, strat_rows, S, 1,
        sc, inf, pl, A_all, H0_all, B_all, C_all, Sb_all)
    st_numscalar(llname, pl)
    st_matrix(scname, sc')
    st_matrix(inname, inf)
    ov = tokens(outvars)
    st_store(., ov[1], touse, A_all)
    st_store(., ov[2], touse, H0_all)
    st_store(., ov[|3 \ 2+p|], touse, B_all)
    st_store(., ov[|3+p \ 2+2*p|], touse, C_all)
    st_store(., ov[|3+2*p \ 2+3*p|], touse, Sb_all)
}


// ---------------------------------------------------------------------
// Core Klein-EM fit (rev 17): shared by the main fit, every bootstrap
// replicate and every profile-likelihood refit. Typed arguments are
// read-only inputs; untyped (aliased) arguments are outputs. Pass
// dolog/dodots = 0/0 for silent use. fixtheta=1 holds theta at theta0
// (profile-likelihood evaluation: re-maximize over beta only).
// ---------------------------------------------------------------------
void stcoxem_em_core(
        real vector t0, real vector t, real vector d, real vector wt,
        real vector gidx, real scalar G, real vector strat, real scalar S,
        real matrix X, real scalar p, real rowvector zbar, real scalar N,
        real scalar maxiter, real scalar coxiter, real scalar tol,
        real scalar ltol, real scalar accelmode, real scalar fixtheta,
        real scalar dolog, real scalar dodots,
        real vector beta0, real scalar theta0,
        beta, theta, iter, converged, H0diff_all, Hi, Di, ll, offset,
        n_theta_att, n_theta_acc, n_beta_att, n_beta_acc, n_sq_att, n_sq_acc)
{
    real vector Wi, Wsum, Wcnt
    real scalar r, s, it2
    real vector betaold, u1row, w1, w2
    real matrix Xs
    real vector t0s, ts, ds, wts, etas, scoretot
    real matrix infotot
    real scalar thetaold, llold, Dtot
    transmorphic strat_rows

    Dtot = sum(wt :* d)
    Wsum = J(G,1,0)
    Wcnt = J(G,1,0)
    for (r=1; r<=N; r++) {
        Wsum[gidx[r]] = Wsum[gidx[r]] + wt[r]
        Wcnt[gidx[r]] = Wcnt[gidx[r]] + 1
    }
    Wi = Wsum :/ Wcnt

    strat_rows = asarray_create("real", 1)
    for (s=1; s<=S; s++) {
        asarray(strat_rows, s, selectindex(strat:==s))
    }

    beta  = beta0
    theta = theta0
    llold = .
    ll    = .
    converged = 0

    real scalar theta_h1, theta_h2
    real vector beta_h1, beta_h2
    theta_h1 = .
    theta_h2 = .
    if (p>0) {
        beta_h1 = J(p,1,.)
        beta_h2 = J(p,1,.)
    }

    n_theta_att = 0; n_theta_acc = 0; n_beta_att = 0; n_beta_acc = 0
    n_sq_att = 0; n_sq_acc = 0

    if (dodots) printf("  EM iterations: ");

    for (iter=1; iter<=maxiter; iter++) {

        // ---- M-step uses the offset from the PREVIOUS E-step (0 on iter 1) ----
        if (iter == 1) offset = J(N,1,0);

        // ---- M-step, part 1: coxiter Newton steps for beta only ----
        // (rev 47a: betaold = beta at the START of the EM cycle, so the
        //  convergence check sees the whole cycle's change for coxiter>1)
        if (p>0) betaold = beta
        real scalar unident
        unident = 0
        for (it2=1; it2<=coxiter; it2++) {
            // (1.1.0: the sweep over the strata moved to stcoxem_allpass,
            //  which also runs the tvc() sweep when cols(zbar) > 0)
            real vector H0tmp, Hrtmp
            real scalar pltmp
            stcoxem_allpass(X, p, zbar, t0, t, d, wt, beta, offset, strat_rows, S, 0,
                scoretot, infotot, pltmp, H0tmp, Hrtmp)
            // rev 47a: invsym() zeroes a row/column it cannot pivot on
            // (unidentified coefficient); flag it instead of silently
            // freezing that coefficient (kept flat: deep nesting breaks
            // Mata's compiler)
            if (p>0) {
                real matrix Iinv
                Iinv = invsym(infotot)
                unident = any(diagonal(Iinv) :== 0)
                if (!unident) beta = beta + Iinv * scoretot
            };
            if (unident) break;
        }
        if (unident) {
            beta = J(p,1,.)
            converged = 0
            break
        };

        // ---- M-step, part 2: one more pass at the final beta for a
        //      baseline hazard (and pl_ll, info) consistent with it ----
        real scalar pl_total
        // ---- Hi, Di: cluster-level (weighted) cumulative hazard / events ----
        real vector Hrow
        stcoxem_allpass(X, p, zbar, t0, t, d, wt, beta, offset, strat_rows, S, 1,
            scoretot, infotot, pl_total, H0diff_all, Hrow)
        Hi = J(G,1,0)
        Di = J(G,1,0)
        for (r=1; r<=N; r++) {
            Hi[gidx[r]] = Hi[gidx[r]] + (wt[r]/Wi[gidx[r]])*Hrow[r]
            Di[gidx[r]] = Di[gidx[r]] + (wt[r]/Wi[gidx[r]])*d[r]
        }

        // ---- E-step ----
        w1 = (1/theta :+ Di) :/ (1/theta :+ Hi)
        w2 = digamma(1/theta :+ Di) :- ln(1/theta :+ Hi)
        u1row  = w1[gidx]
        offset = ln(u1row)

        // ---- theta M-step (skipped when fixtheta) ----
        thetaold = theta
        if (!fixtheta) theta = stcoxem_theta_step(w1, w2, Wi, theta, 100, 1e-10)
        // rev 59 (B21): the callers report a missing theta
        if (theta >= .) {
            converged = 0
            break
        };

        // ---- EM acceleration: 2=squarem (default), 1=aitken, 0=none ----
        real scalar jumped
        if (accelmode == 1) {
            stcoxem_aitken_update(1, p, theta, beta, theta_h1, theta_h2, beta_h1, beta_h2,
                n_theta_att, n_theta_acc, n_beta_att, n_beta_acc, jumped)
        }
        else if (accelmode == 2) {
            stcoxem_squarem_update(accelmode, p, theta, beta, theta_h1, theta_h2, beta_h1, beta_h2,
                n_sq_att, n_sq_acc, jumped)
        }
        else {
            jumped = 0
        }

        // ---- resync after an accelerated jump (rev 21): Hi, Di, H0diff_all
        //      and offset were computed from the PRE-jump beta/theta ----
        if (jumped) {
            real vector Hrowj, sc_j
            real matrix in_j
            real scalar pl_totalj
            stcoxem_allpass(X, p, zbar, t0, t, d, wt, beta, offset, strat_rows, S, 1,
                sc_j, in_j, pl_totalj, H0diff_all, Hrowj)
            pl_total = pl_totalj

            Hi = J(G,1,0)
            Di = J(G,1,0)
            for (r=1; r<=N; r++) {
                Hi[gidx[r]] = Hi[gidx[r]] + (wt[r]/Wi[gidx[r]])*Hrowj[r]
                Di[gidx[r]] = Di[gidx[r]] + (wt[r]/Wi[gidx[r]])*d[r]
            }

            w1 = (1/theta :+ Di) :/ (1/theta :+ Hi)
            w2 = digamma(1/theta :+ Di) :- ln(1/theta :+ Hi)
            u1row  = w1[gidx]
            offset = ln(u1row)
        }

        // ---- marginal log-likelihood monitor. REV 31: the offset-partial-
        //      likelihood trick (offset=ln(w1)) leaves a spurious
        //      sum(Di*ln(w1)) term in pl_total's VALUE (harmless for beta,
        //      but it corrupts curvature in theta), so it is subtracted.
        //      Rev 50 adds the constant D = sum(wt*d), so ll is on stcox's
        //      scale (lrtest, estat ic, LR test of theta=0). ----
        real scalar a
        real vector lgratio
        a = 1/theta
        lgratio = stcoxem_lgammaratio(Di, a)
        // rev 40: cluster-level terms scaled by Wi (cluster replication
        // weight); Hi/Di are per-copy (weight-normalized) quantities.
        // rev 50: + Dtot = sum(wt*d) puts ll on stcox's scale. At the
        // Breslow point the expression before Dtot equals the marginal
        // log likelihood minus sum_k d_k ln d_k; stcox, shared() reports
        // a scale that equals the Breslow partial likelihood as theta->0,
        // where the marginal ll tends to PL + sum d ln d - D. Hence
        // ll_stcox = (expression) + D: a data-only constant, valid with
        // ties, strata, late entry; under pweights D is weighted (k copies).
        ll = pl_total - sum(Wi :* Di :* ln(w1)) + sum( Wi :* ( lgratio :- Di:*ln(a)
                              :- (Di :+ a) :* stcoxem_log1p(Hi:/a) ) ) + Dtot

        if (dolog) {
            printf("  EM iter %3.0f:  logL = %12.4f   theta = %8.5f\n", iter, ll, theta)
        }
        else if (dodots) {
            printf(".")
        };

        // ---- convergence (rev 47a, Stata convention): parameter change
        //      |new-old|/(|old|+1) below tol AND relative change of the
        //      log likelihood |ll-llold|/(|llold|+1) below ltol ----
        real scalar parchange, llchange
        parchange = abs(theta-thetaold)/(abs(thetaold)+1)
        if (p>0) parchange = max((parchange, max(abs(beta-betaold):/(abs(betaold):+1))));
        llchange = (llold < . ? abs(ll-llold)/(abs(llold)+1) : .)
        if (iter>1 & parchange < tol & llchange < ltol) {
            converged = 1
            break
        };
        llold = ll
    }
    if (dodots) printf("\n");
}


// ---------------------------------------------------------------------
// rev 50: comparison model for the LR test of theta=0 -- plain Cox
// (Breslow ties, same sample/strata/weights/X) by Newton-Raphson with step
// halving. stcox_fr fits it with -cox ..., nocoef norefine-; same model,
// validated against -stcox- in the rev 50 tests. Returns the log partial
// likelihood (stcox's scale); conv_out = 1 if converged.
// ---------------------------------------------------------------------
real scalar stcoxem_cox_pass(
        real vector t0, real vector t, real vector d, real vector wt,
        transmorphic strat_rows, real scalar S, real matrix X, real scalar p,
        real rowvector zbar, real vector beta, score, info)
{
    real scalar s, llv, pl_s
    real vector ridx, eta, score_s, rowH0_s
    real matrix info_s, rD_s, rS_s
    real vector A_t, Ar_t
    real matrix B_t, C_t, Sb_t

    // 1.1.0: tvc() -- the same model with the tvc sweep (no offset)
    if (cols(zbar) > 0) {
        stcoxem_tvc_pass_all(X, p, zbar, t0, t, d, wt, beta, J(rows(t),1,0),
            strat_rows, S, 0, score, info, llv, A_t, Ar_t, B_t, C_t, Sb_t)
        return(llv)
    }
    if (p>0) eta = X*beta
    else     eta = J(rows(t),1,0);
    llv   = 0
    score = J(p,1,0)
    info  = J(p,p,0)
    for (s=1; s<=S; s++) {
        ridx = asarray(strat_rows, s)
        if (rows(ridx)==0) continue;
        stcoxem_stratum_pass((p>0 ? X[ridx,.] : J(rows(ridx),0,.)),
            t0[ridx], t[ridx], d[ridx], wt[ridx], eta[ridx], 0,
            score_s, info_s, pl_s, rowH0_s, rD_s, rS_s)
        llv = llv + pl_s
        if (p>0) {
            score = score + score_s
            info  = info  + info_s
        };
    }
    return(llv)
}

real scalar stcoxem_cox_ll(
        real vector t0, real vector t, real vector d, real vector wt,
        real vector strat, real scalar S, real matrix X, real scalar p,
        real rowvector zbar,
        real scalar tol, real scalar ltol, real scalar maxit, conv_out)
{
    real scalar s, it, h, llv, llnew, parchange, llchange
    real vector beta, bnew, step, score, scnew
    real matrix info, infnew
    transmorphic strat_rows

    strat_rows = asarray_create("real", 1)
    for (s=1; s<=S; s++) {
        asarray(strat_rows, s, selectindex(strat:==s))
    }
    beta = J(p,1,0)
    llv  = stcoxem_cox_pass(t0, t, d, wt, strat_rows, S, X, p, zbar, beta, score, info)
    conv_out = 1
    if (p==0) return(llv);

    conv_out = 0
    for (it=1; it<=maxit; it++) {
        step = cholsolve(info, score)
        if (hasmissing(step)) step = invsym(info)*score;
        // step halving until the log likelihood does not decrease
        for (h=0; h<=30; h++) {
            bnew  = beta + step/(2^h)
            llnew = stcoxem_cox_pass(t0, t, d, wt, strat_rows, S, X, p, zbar, bnew, scnew, infnew)
            if (llnew < .) {
                if (llnew >= llv - 1e-12*(abs(llv)+1)) break;
            };
        }
        if (llnew >= .) return(.);
        parchange = max(abs(bnew-beta):/(abs(beta):+1))
        llchange  = abs(llnew-llv)/(abs(llv)+1)
        beta  = bnew
        llv   = llnew
        score = scnew
        info  = infnew
        if (parchange < tol & llchange < ltol) {
            conv_out = 1
            break
        };
    }
    return(llv)
}


// ---------------------------------------------------------------------
// Profile log-likelihood at a FIXED theta (rev 26): one call to
// stcoxem_em_core with fixtheta=1. beta_warm is the warm start (chained by
// callers); beta_out/conv_out are aliased outputs.
// ---------------------------------------------------------------------
real scalar stcoxem_profile_ll(
        real vector t0, real vector t, real vector d, real vector wt,
        real vector gidx, real scalar G, real vector strat, real scalar S,
        real matrix X, real scalar p, real rowvector zbar, real scalar N,
        real scalar maxiter, real scalar coxiter, real scalar tol,
        real scalar ltol, real scalar accelmode, real scalar theta_fixed,
        real vector beta_warm,
        beta_out, conv_out)
{
    real scalar theta_r, iter_r, converged_r, ll_r
    real vector H0diff_r, Hi_r, Di_r, offset_r
    real scalar nt_att_r, nt_acc_r, nb_att_r, nb_acc_r, nsq_att_r, nsq_acc_r

    stcoxem_em_core(t0, t, d, wt, gidx, G, strat, S, X, p, zbar, N,
        maxiter, coxiter, tol, ltol, accelmode, 1, 0, 0,
        beta_warm, theta_fixed,
        beta_out, theta_r, iter_r, converged_r, H0diff_r, Hi_r, Di_r, ll_r, offset_r,
        nt_att_r, nt_acc_r, nb_att_r, nb_acc_r, nsq_att_r, nsq_acc_r)

    conv_out = converged_r
    return(ll_r)
}


// ---------------------------------------------------------------------
// One profile-likelihood CI bound for theta (rev 26): bracket-then-bisect
// on theta with geometric steps/geometric-mean bisection. direction<0 =
// lower bound, >0 = upper bound. Returns theta_floor or 1e6 if the search
// leaves a sane range. Each evaluation warm-starts from the previous
// converged beta.
// ---------------------------------------------------------------------
real scalar stcoxem_profile_bound(
        real vector t0, real vector t, real vector d, real vector wt,
        real vector gidx, real scalar G, real vector strat, real scalar S,
        real matrix X, real scalar p, real rowvector zbar, real scalar N,
        real scalar maxiter, real scalar coxiter, real scalar tol,
        real scalar ltol, real scalar accelmode, real scalar theta_hat,
        real vector beta_hat,
        real scalar target_ll, real scalar direction, real scalar theta_floor,
        real scalar showprog, n_nonconverged)
{
    real scalar factor, theta_in, theta_out, ll_out, ll_mid, mid, conv, step
    real vector beta_cur, beta_new

    factor   = (direction < 0 ? (1/1.6) : 1.6)
    theta_in = theta_hat
    theta_out = theta_hat
    beta_cur = beta_hat

    step = 0
    while (step < 60) {
        theta_out = theta_out * factor
        if (theta_out < theta_floor | theta_out > 1e6) {
            return(direction < 0 ? theta_floor : 1e6)
        }
        ll_out = stcoxem_profile_ll(t0,t,d,wt,gidx,G,strat,S,X,p,zbar,N,
            maxiter,coxiter,tol,ltol,accelmode,theta_out,beta_cur, beta_new,conv)
        beta_cur = beta_new
        if (showprog) printf(".")
        if (!conv) n_nonconverged = n_nonconverged + 1
        if (ll_out < target_ll) break
        theta_in = theta_out
        step++
    }

    step = 0
    while (step < 60) {
        mid = sqrt(theta_in * theta_out)
        ll_mid = stcoxem_profile_ll(t0,t,d,wt,gidx,G,strat,S,X,p,zbar,N,
            maxiter,coxiter,tol,ltol,accelmode,mid,beta_cur, beta_new,conv)
        beta_cur = beta_new
        if (showprog) printf(".")
        if (!conv) n_nonconverged = n_nonconverged + 1
        if (ll_mid >= target_ll) theta_in = mid
        else                     theta_out = mid
        if (abs(theta_in - theta_out) < 1e-5*theta_hat + 1e-8) break
        step++
    }
    return(theta_in)
}


// ---------------------------------------------------------------------
// Full EM driver.
// ---------------------------------------------------------------------
// ---------------------------------------------------------------------
// rev 51: ln u_i at fixed beta (through xb) and theta -- the EM E-step
// iterated to its fixed point: offset -> Breslow baseline (per stratum) ->
// Hi, Di -> w1 = (a+Di)/(a+Hi) -> offset = ln w1. Same Hi/Di/Wi
// conventions as stcoxem_em_core. xb is centred (u is invariant to it).
// Writes ln u to outvar (touse rows); sets locals lnu_conv, lnu_iter.
// ---------------------------------------------------------------------
void stcoxem_lnu(string scalar xbvar, string scalar sharedvar,
        string scalar stratvar, string scalar wtvar, string scalar touse,
        string scalar outvar, string scalar zgvar, string scalar fvar)
{
    real vector t0, t, d, eta, gidx, strat, wt, Wsum, Wcnt, Wi
    real vector offset, offold, H0diff_all, Hrow, Hi, Di, w1, ridx
    real vector score_s, rowH0diff_s, zg, fv, A_s, Ar_s
    real matrix info_s, rowDbar1_s, rowSbar1_s, B_s, C_s
    real scalar N, G, S, s, r, it, maxit, conv, theta, a, pl_ll_s, dotvc
    transmorphic strat_rows

    theta = st_numscalar("e(theta)")
    t0    = st_data(., "_t0", touse)
    t     = st_data(., "_t",  touse)
    d     = st_data(., "_d",  touse)
    eta   = st_data(., xbvar, touse)
    strat = st_data(., stratvar, touse)
    wt    = st_data(., wtvar, touse)
    gidx  = stcoxem_group(st_data(., sharedvar, touse), G)
    N = rows(t)
    S = max(strat)
    eta = eta :- mean(eta)
    // tvc(): z'g (one column, coefficient 1) and f(t); centring z'g leaves u
    // unchanged (the shift c*f(tau) is common to the risk set at tau)
    dotvc = (zgvar != "")
    if (dotvc) {
        zg = st_data(., zgvar, touse)
        zg = zg :- mean(zg)
        fv = st_data(., fvar, touse)
    }

    Wsum = J(G,1,0)
    Wcnt = J(G,1,0)
    for (r=1; r<=N; r++) {
        Wsum[gidx[r]] = Wsum[gidx[r]] + wt[r]
        Wcnt[gidx[r]] = Wcnt[gidx[r]] + 1
    }
    Wi = Wsum :/ Wcnt
    strat_rows = asarray_create("real", 1)
    for (s=1; s<=S; s++) {
        asarray(strat_rows, s, selectindex(strat:==s))
    }

    a = 1/theta
    offset = J(N,1,0)
    maxit = 10000
    conv = 0
    for (it=1; it<=maxit; it++) {
        H0diff_all = J(N,1,0)
        for (s=1; s<=S; s++) {
            ridx = asarray(strat_rows, s)
            if (rows(ridx)==0) continue
            if (dotvc) {
                // rowA = sum over the record's interval of exp(z'g f) dL0
                stcoxem_stratum_pass_tvc(J(rows(ridx),0,.), zg[ridx], fv[ridx],
                    t0[ridx], t[ridx], d[ridx], wt[ridx], J(0,1,.), 1,
                    eta[ridx] :+ offset[ridx], 0, 0,
                    score_s, info_s, pl_ll_s, A_s, Ar_s, B_s, C_s, rowSbar1_s)
                H0diff_all[ridx] = A_s
                continue
            }
            stcoxem_stratum_pass(J(rows(ridx),0,.), t0[ridx], t[ridx], d[ridx],
                wt[ridx], eta[ridx] :+ offset[ridx], 0,
                score_s, info_s, pl_ll_s, rowH0diff_s, rowDbar1_s, rowSbar1_s)
            H0diff_all[ridx] = rowH0diff_s
        }
        Hrow = H0diff_all :* exp(eta)
        Hi = J(G,1,0)
        Di = J(G,1,0)
        for (r=1; r<=N; r++) {
            Hi[gidx[r]] = Hi[gidx[r]] + (wt[r]/Wi[gidx[r]])*Hrow[r]
            Di[gidx[r]] = Di[gidx[r]] + (wt[r]/Wi[gidx[r]])*d[r]
        }
        w1 = (a :+ Di) :/ (a :+ Hi)
        offold = offset
        offset = ln(w1[gidx])
        if (max(abs(offset :- offold)) < 1e-12) {
            conv = 1
            break
        }
    }
    st_store(., outvar, touse, offset)
    st_local("lnu_conv", strofreal(conv))
    st_local("lnu_iter", strofreal(it <= maxit ? it : maxit))
}


// ---------------------------------------------------------------------
// vce(bootstrap): one replication, and parallel().
// stcoxem_clusrows(): record numbers ordered by group, then by position
//   (ord), and the first and last place of each group in ord (info).
// stcoxem_resample(): the records of the drawn groups, slot by slot, and
//   their new group numbers 1..G.
// stcoxem_boot_rep(): fit on the resample draw (a G-vector of group numbers).
//   Used by the main Stata and by the workers of parallel(), so that both
//   compute the same. Outputs: beta_r, theta_r, iter_r, converged_r.
// ---------------------------------------------------------------------
void stcoxem_clusrows(real vector gidx, ord, info)
{
    ord  = order((gidx, (1::rows(gidx))), (1,2))
    info = panelsetup(gidx[ord], 1)
}

void stcoxem_resample(real vector draw, real vector ord, real matrix info,
        real scalar G, ridx_all, newgid_all)
{
    real scalar slot, a, n, pos
    real vector len

    len        = info[draw,2] - info[draw,1] :+ 1
    ridx_all   = J(sum(len),1,.)
    newgid_all = J(rows(ridx_all),1,.)
    pos = 1
    for (slot=1; slot<=G; slot++) {
        a = info[draw[slot],1]
        n = len[slot]
        ridx_all[|pos \ pos+n-1|]   = ord[|a \ a+n-1|]
        newgid_all[|pos \ pos+n-1|] = J(n,1,slot)
        pos = pos + n
    }
}

void stcoxem_boot_rep(real vector draw, real vector ord, real matrix info, real scalar G,
        real vector t0, real vector t, real vector d, real vector wt,
        real vector strat, real scalar S, real matrix X, real scalar p,
        real rowvector zbar, real scalar maxiter, real scalar coxiter,
        real scalar tol, real scalar ltol, real scalar accelmode,
        real vector beta0, real scalar theta0,
        beta_r, theta_r, iter_r, converged_r)
{
    real scalar ll_r
    real vector ridx_all, newgid_all
    real vector H0diff_r, Hi_r, Di_r, offset_r
    real scalar nt_att_r, nt_acc_r, nb_att_r, nb_acc_r, nsq_att_r, nsq_acc_r

    stcoxem_resample(draw, ord, info, G, ridx_all, newgid_all)
    stcoxem_em_core(t0[ridx_all], t[ridx_all], d[ridx_all], wt[ridx_all],
        newgid_all, G, strat[ridx_all], S,
        (p>0 ? X[ridx_all,.] : J(rows(ridx_all),0,.)), p, zbar, rows(ridx_all),
        maxiter, coxiter, tol, ltol, accelmode, 0, 0, 0, beta0, theta0,
        beta_r, theta_r, iter_r, converged_r, H0diff_r, Hi_r, Di_r, ll_r,
        offset_r, nt_att_r, nt_acc_r, nb_att_r, nb_acc_r, nsq_att_r, nsq_acc_r)
}

// a new file with one matrix (an unfinished one of a lost worker is replaced)
void stcoxem_par_put(string scalar fn, real matrix M)
{
    real scalar fh

    if (fileexists(fn)) unlink(fn)
    fh = fopen(fn, "w")
    fputmatrix(fh, M)
    fclose(fh)
}

real matrix stcoxem_par_get(string scalar fn)
{
    real scalar fh
    real matrix M

    fh = fopen(fn, "r")
    M  = fgetmatrix(fh)
    fclose(fh)
    return(M)
}

// the resamples of replications r1..r2, one file each
void stcoxem_par_draw(string scalar dir, real scalar G, real scalar r1, real scalar r2)
{
    real scalar r

    for (r=r1; r<=r2; r++) {
        stcoxem_par_put(dir + "/task_" + strofreal(r, "%12.0f"), ceil(runiform(G,1):*G))
    }
}

// Main Stata: write the data, run the scheduler (ParBoot), collect the
// results. Returns reps x (5+p): finished, theta, iter, converged, worker,
// beta'; finished = 0 where the main Stata has to compute the replication.
real matrix stcoxem_par_run(string scalar dir, real scalar reps,
        real scalar showprog, real scalar every,
        real vector t0, real vector t, real vector d, real vector wt,
        real vector gidx, real scalar G, real vector strat, real scalar S,
        real matrix X, real scalar p, real rowvector zbar, real scalar maxiter,
        real scalar coxiter, real scalar tol, real scalar ltol,
        real scalar accelmode, real scalar usebswarm, real vector beta,
        real scalar theta)
{
    real scalar fh, rc, i, r, mb
    real matrix R
    real rowvector one
    string vector nm
    real vector val
    string scalar cmd, q1, q2

    R = J(reps, 5+p, .)
    R[.,1] = J(reps,1,0)

    fh = fopen(dir + "/data", "w")
    fputmatrix(fh, (G, S, p, cols(X), cols(zbar), maxiter, coxiter, tol, ltol, accelmode, usebswarm, theta))
    fputmatrix(fh, (t0, t, d, wt, gidx, strat))
    if (cols(X) > 0)    fputmatrix(fh, X)
    if (cols(zbar) > 0) fputmatrix(fh, zbar)
    if (p > 0)          fputmatrix(fh, beta)
    fclose(fh)
    mb = ceil(8*rows(t)*(6 + cols(X))/1048576)

    // commands run by stata() may clear the r() results stored so far
    nm  = st_dir("r()", "numscalar", "*", 1)
    val = J(rows(nm),1,.)
    for (i=1; i<=rows(nm); i++) val[i] = st_numscalar(nm[i])

    q1  = char(96) + char(34)
    q2  = char(34) + char(39)
    cmd = "stcoxem _pboot " + q1 + dir + q2 + sprintf(" %12.0f %12.0f %12.0f %g %g ", G, reps, mb, showprog, every) +
        st_local("par_cap") + " " + q1 + st_local("par_exe") + q2
    rc  = _stata(cmd)
    if (rc == 1) exit(1)
    if (rc) printf("{txt}note: parallel() stopped with error %g; the remaining replications run in this Stata.\n", rc)
    for (i=1; i<=rows(nm); i++) st_numscalar(nm[i], val[i])

    for (r=1; r<=reps; r++) {
        if (fileexists(dir + "/ok_" + strofreal(r, "%12.0f"))) {
            one = stcoxem_par_get(dir + "/res_" + strofreal(r, "%12.0f"))
            if (cols(one) == 4+p) R[r,.] = (1, one)
        }
    }
    return(R)
}

// the main Stata's sign of life ("" if it cannot be read now)
string scalar stcoxem_par_beat(string scalar dir)
{
    real scalar fh
    string matrix s

    fh = _fopen(dir + "/beat", "r")
    if (fh < 0) return("")
    s = fget(fh)
    fclose(fh)
    if (rows(s) == 0) return("")
    return(s[1,1])
}

// One worker process: read the data, then do the orders go_<w>_<n> until the
// main Stata stops it or shows no sign of life for limit seconds.
void stcoxem_par_worker(string scalar dir, real scalar w, real scalar limit)
{
    real scalar fh, n, r, polls, same, theta_r, iter_r, converged_r
    real scalar G, S, p, maxiter, coxiter, tol, ltol, accelmode, theta0
    real rowvector sc, zbar
    real matrix D, X
    real vector beta0, beta_r
    string scalar go, b, last, rs
    real vector ord
    real matrix info

    fh   = fopen(dir + "/data", "r")
    sc   = fgetmatrix(fh)
    D    = fgetmatrix(fh)
    X    = J(rows(D),0,.)
    zbar = J(1,0,.)
    if (sc[4] > 0) X = fgetmatrix(fh)
    if (sc[5] > 0) zbar = fgetmatrix(fh)
    p     = sc[3]
    beta0 = J(p,1,0)
    if (p > 0 & sc[11]) beta0 = fgetmatrix(fh)
    fclose(fh)
    G = sc[1]
    S = sc[2]
    maxiter   = sc[6]
    coxiter   = sc[7]
    tol       = sc[8]
    ltol      = sc[9]
    accelmode = sc[10]
    theta0    = (sc[11] ? sc[12] : 0.5)
    stcoxem_clusrows(D[.,5], ord, info)
    fh = fopen(dir + "/ready_" + strofreal(w), "w")
    fclose(fh)

    n     = 1
    polls = 0
    same  = 0
    last  = ""
    while (same < limit) {
        go = dir + "/go_" + strofreal(w) + "_" + strofreal(n, "%12.0f")
        r  = .
        if (fileexists(go)) {
            fh = _fopen(go, "r")
            if (fh >= 0) {
                r = strtoreal(fget(fh))
                fclose(fh)
            }
        }
        if (r < .) {
            rs = strofreal(r, "%12.0f")
            stcoxem_boot_rep(stcoxem_par_get(dir + "/task_" + rs), ord, info, G,
                D[.,1], D[.,2], D[.,3], D[.,4], D[.,6], S, X, p, zbar,
                maxiter, coxiter, tol, ltol, accelmode, beta0, theta0,
                beta_r, theta_r, iter_r, converged_r)
            stcoxem_par_put(dir + "/res_" + rs, (theta_r, iter_r, converged_r, w, (p > 0 ? beta_r' : J(1,0,.))))
            fh = fopen(dir + "/ok_" + rs, "w")
            fclose(fh)
            n++
            same = 0
        }
        else {
            stata("sleep 50")
            polls++
            if (mod(polls, 20) == 0) {
                b = stcoxem_par_beat(dir)
                if (b == last | b == "") same++
                else {
                    same = 0
                    last = b
                }
            }
        }
    }
}


void stcoxem_driver(
        string scalar xvars, string scalar sharedvar, string scalar stratvar,
        string scalar wtvar, string scalar touse, string scalar subjvar,
        real scalar S, real scalar maxiter, real scalar coxiter,
        real scalar tol, real scalar ltol, real scalar dolog, real scalar dodots,
        real scalar accelmode, real scalar vcemode,
        string scalar genvar, real scalar reps, real scalar bsseed,
        real scalar usebswarm, real scalar doplci, real scalar level,
        real scalar doplse, string scalar ufvar, string scalar clusvar,
        real scalar dolrtest, string scalar tvcvars, string scalar fvar)
{
    real vector t0, t, d, cid, strat, wt, subj
    real matrix X
    real scalar N, p, G, s, r, iter, converged
    real vector gidx, Wi, Wsum, Wcnt
    real vector beta
    real scalar theta, se_theta, ll
    real vector Hi, Di, H0diff_all
    string vector xnames
    real matrix V, Vbeta
    real vector offset
    real matrix infotot, rowDbar1_all, rowSbar1_all
    real scalar n_theta_att, n_theta_acc, n_beta_att, n_beta_acc, n_sq_att, n_sq_acc
    transmorphic strat_rows

    t0    = st_data(., "_t0", touse)
    t     = st_data(., "_t",  touse)
    d     = st_data(., "_d",  touse)
    cid   = st_data(., sharedvar, touse)
    strat = st_data(., stratvar, touse)
    wt    = st_data(., wtvar, touse)
    subj  = st_data(., subjvar, touse)
    if (strtrim(xvars) != "") {
        xnames = tokens(xvars)
        X = st_data(., xnames, touse)
        p = cols(X)
    }
    else {
        X = J(rows(t),0,.)
        p = 0
        xnames = J(1,0,"")
    };
    N = rows(t)

    // rev 47a: centre the covariates (estimation-sample column means).
    // Cox partial likelihood, beta, theta, ll and all variances are
    // invariant to this shift; the Breslow baseline is then the hazard at
    // x = xbar and is rescaled to x = 0 at output (exp(-xbar*beta)).
    real rowvector xbar
    if (p>0) {
        xbar = mean(X)
        X = X :- xbar
    };

    // 1.1.0, tvc(): X becomes (Xm, Z, f) -- the q tvc columns centred at
    // zbar, then f(t) per record (read only at failure times); p counts the
    // coefficients (pm main + q tvc). q = cols(zbar) = 0 without tvc().
    real scalar q, pm
    real rowvector zbar
    real matrix Z
    string matrix cstripe
    zbar = J(1,0,.)
    q    = 0
    pm   = p
    if (strtrim(tvcvars) != "") {
        Z    = st_data(., tokens(tvcvars), touse)
        q    = cols(Z)
        zbar = mean(Z)
        X    = (X, Z :- zbar, st_data(., fvar, touse))
        p    = pm + q
        Z    = J(0,0,.)
        cstripe = (J(pm,1,"main") \ J(q,1,"tvc")), (xnames' \ tokens(tvcvars)')
    }
    else if (p>0) cstripe = (J(p,1,""), xnames')

    gidx = stcoxem_group(cid, G)
    real scalar GS
    real vector sgidx
    sgidx = stcoxem_group(subj, GS)

    // ---- main fit: cold-started at beta=0, theta=0.5 ----
    stcoxem_em_core(t0, t, d, wt, gidx, G, strat, S, X, p, zbar, N,
        maxiter, coxiter, tol, ltol, accelmode, 0, dolog, dodots, J(p,1,0), 0.5,
        beta, theta, iter, converged, H0diff_all, Hi, Di, ll, offset,
        n_theta_att, n_theta_acc, n_beta_att, n_beta_acc, n_sq_att, n_sq_acc)
    if (theta >= .) {
        errprintf("theta became missing during the EM; the model cannot be fit\n")
        exit(498)
    }
    if (p>0) {
        if (hasmissing(beta)) {
            errprintf("coefficients not identified during the EM (covariates" +
                " collinear, or without variation within the risk sets);" +
                " remove covariates and refit\n")
            exit(459)
        }
    }

    // ---- rev 50: comparison model (plain Cox) for the LR test of theta=0 ----
    if (dolrtest) {
        // (names llcmp*: ll_c is already the plse centre point below)
        real scalar llcmp, llcmp_conv
        llcmp = stcoxem_cox_ll(t0, t, d, wt, strat, S, X, p, zbar, 1e-10, 1e-12, 100, llcmp_conv)
        st_numscalar("r(ll_c)", llcmp)
        st_numscalar("r(ll_c_conv)", llcmp_conv)
    }

    // Aitken/SQUAREM accept/reject counts are kept in e() for anyone who
    // wants to inspect them (ereturn list), but not printed on every fit.
    st_numscalar("r(aitken_theta_att)", n_theta_att)
    st_numscalar("r(aitken_theta_acc)", n_theta_acc)
    st_numscalar("r(aitken_beta_att)", n_beta_att)
    st_numscalar("r(aitken_beta_acc)", n_beta_acc)
    st_numscalar("r(squarem_att)", n_sq_att)
    st_numscalar("r(squarem_acc)", n_sq_acc)

    // ---- plci(): profile-likelihood CI for theta (rev 26). Independent
    //      of vce(); sidesteps the Louis decomposition entirely. Each
    //      bound = bracket search + bisection, each step a full EM refit. ----
    if (doplci) {
        real scalar target_ll, theta_pl_lower, theta_pl_upper, n_pl_nonconv
        real scalar showprog_pl

        showprog_pl = (dolog | dodots)
        target_ll = ll - invchi2(1, level/100)/2
        n_pl_nonconv = 0

        if (showprog_pl) printf("  Profile-likelihood CI for theta: ")
        theta_pl_lower = stcoxem_profile_bound(t0, t, d, wt, gidx, G, strat, S,
            X, p, zbar, N, maxiter, coxiter, tol, ltol, accelmode, theta, beta,
            target_ll, -1, 1e-6, showprog_pl, n_pl_nonconv)
        theta_pl_upper = stcoxem_profile_bound(t0, t, d, wt, gidx, G, strat, S,
            X, p, zbar, N, maxiter, coxiter, tol, ltol, accelmode, theta, beta,
            target_ll, 1, 1e-6, showprog_pl, n_pl_nonconv)
        if (showprog_pl) printf("\n")

        printf("  Profile-likelihood CI for theta: [%9.6f, %9.6f]\n",
            theta_pl_lower, theta_pl_upper)
        if (n_pl_nonconv > 0) {
            printf("  (%g of the profile refits above did not converge" +
                " within maxiter() -- treat these bounds as provisional;" +
                " consider raising maxiter())\n", n_pl_nonconv)
        }
        st_numscalar("r(theta_pl_lower)", theta_pl_lower)
        st_numscalar("r(theta_pl_upper)", theta_pl_upper)
        st_numscalar("r(theta_pl_nonconv)", n_pl_nonconv)
    }

    // ---- plse (rev 28-30): numerical 2nd derivative of the profile
    //      log-likelihood at the MLE, se = 1/sqrt(-ll''). Relative steps
    //      hrel1=0.01 and hrel2=0.005 (x theta); refits use a dedicated
    //      tight tolerance tol_pl; the CENTER point is refit at tol_pl too.
    //      Reported (Richardson-extrapolated) only if both curvatures are
    //      negative and agree within 25%; otherwise missing. Also missing
    //      (r(theta_rise) = 1) when theta is not at a maximum: ll falls in
    //      theta there, and the parabola through the three points has its
    //      top at or below 0 (or no top). The maximum is then at theta = 0,
    //      or not reached, and a curvature gives no standard error. ----
    if (doplse) {
        real scalar hrel1, hrel2, h1, h2, tol_pl
        real scalar ll_p1, ll_m1, ll_p2, ll_m2
        real scalar conv_p1, conv_m1, conv_p2, conv_m2, n_prof_nonconv
        real scalar D1, D2, Drich, reldiff, se_theta_profile, slope, rise
        real vector beta_p1, beta_m1, beta_p2, beta_m2

        hrel1 = 0.01
        hrel2 = 0.005
        h1 = theta * hrel1
        h2 = theta * hrel2
        tol_pl = min((tol, 1e-10))
        real scalar ltol_pl
        ltol_pl = min((ltol, 1e-12))
        n_prof_nonconv = 0

        real scalar ll_c, conv_c
        real vector beta_c
        ll_c = stcoxem_profile_ll(t0,t,d,wt,gidx,G,strat,S,X,p,zbar,N,
            maxiter,coxiter,tol_pl,ltol_pl,accelmode, theta, beta, beta_c, conv_c)
        if (!conv_c) n_prof_nonconv = n_prof_nonconv + 1

        ll_p1 = stcoxem_profile_ll(t0,t,d,wt,gidx,G,strat,S,X,p,zbar,N,
            maxiter,coxiter,tol_pl,ltol_pl,accelmode, theta+h1, beta_c, beta_p1, conv_p1)
        if (!conv_p1) n_prof_nonconv = n_prof_nonconv + 1
        ll_m1 = stcoxem_profile_ll(t0,t,d,wt,gidx,G,strat,S,X,p,zbar,N,
            maxiter,coxiter,tol_pl,ltol_pl,accelmode, theta-h1, beta_c, beta_m1, conv_m1)
        if (!conv_m1) n_prof_nonconv = n_prof_nonconv + 1
        ll_p2 = stcoxem_profile_ll(t0,t,d,wt,gidx,G,strat,S,X,p,zbar,N,
            maxiter,coxiter,tol_pl,ltol_pl,accelmode, theta+h2, beta_c, beta_p2, conv_p2)
        if (!conv_p2) n_prof_nonconv = n_prof_nonconv + 1
        ll_m2 = stcoxem_profile_ll(t0,t,d,wt,gidx,G,strat,S,X,p,zbar,N,
            maxiter,coxiter,tol_pl,ltol_pl,accelmode, theta-h2, beta_c, beta_m2, conv_m2)
        if (!conv_m2) n_prof_nonconv = n_prof_nonconv + 1

        D1 = (ll_p1 - 2*ll_c + ll_m1) / (h1^2)
        D2 = (ll_p2 - 2*ll_c + ll_m2) / (h2^2)

        // se_theta_profile (Richardson-extrapolated numerical 2nd derivative
        // of the profile log-likelihood) is computed here and reported via
        // e(se_theta)/e(se_theta_profile); the intermediate diagnostics
        // (step-size agreement, curvature sign, nonconvergence count) are
        // no longer printed on every fit -- e(theta_profile_nonconv) still
        // reports how many of the 5 internal refits failed to converge.
        if (D1 < 0 & D2 < 0) {
            reldiff = abs(D2 - D1) / abs(D1)
            if (reldiff <= 0.25) {
                Drich = (4*D2 - D1) / 3
                if (Drich < 0) se_theta_profile = 1 / sqrt(-Drich)
                else           se_theta_profile = .
            }
            else {
                se_theta_profile = .
            }
        }
        else {
            se_theta_profile = .
        }
        slope = (ll_p2 - ll_m2) / (2*h2)
        rise  = 0
        if (slope < 0) {
            if (D2 >= 0) rise = 1
            else         rise = (theta - slope/D2 <= 0)
        }
        if (rise) se_theta_profile = .
        st_numscalar("r(theta_rise)", rise)
        st_numscalar("r(se_theta_profile)", se_theta_profile)
        st_numscalar("r(theta_profile_nonconv)", n_prof_nonconv)
    }

    // ---- Wi and strat_rows are local to stcoxem_em_core; rebuild here ----
    Wsum = J(G,1,0)
    Wcnt = J(G,1,0)
    for (r=1; r<=N; r++) {
        Wsum[gidx[r]] = Wsum[gidx[r]] + wt[r]
        Wcnt[gidx[r]] = Wcnt[gidx[r]] + 1
    }
    Wi = Wsum :/ Wcnt

    strat_rows = asarray_create("real", 1)
    for (s=1; s<=S; s++) {
        asarray(strat_rows, s, selectindex(strat:==s))
    }

    // ---- ONE extra pass at the converged (beta,offset), only if oim/
    //      robust was requested: infotot plus the rowDbar1/rowSbar1
    //      sensitivity outputs. ----
    // tvc(): the same pass from the tvc sweep. Per record, B (sum of
    // exp(z'g f) dL0 xt(tau)) takes the place of X:*H0diff_all, C (sum of
    // exp(z'g f) dL0 xbar(tau)) the place of rowDbar1, xt(t_j) = (xm_j,
    // z_j f(t_j)) the place of x_j in the event term, and exp(xm'bm) the
    // place of exp(x'b) (tvc_design.md section 3, M2).
    real matrix XH_all, Xown
    real vector rm_all
    if (p>0 & q>0 & (vcemode==1 | vcemode==2)) {
        real vector sc_tv, A_tv, Aref_tv
        real scalar pl_tv
        stcoxem_tvc_pass_all(X, p, zbar, t0, t, d, wt, beta, offset,
            strat_rows, S, 1, sc_tv, infotot, pl_tv, A_tv, Aref_tv,
            XH_all, rowDbar1_all, rowSbar1_all)
        Xown = X[|1,1 \ N,p|]
        Xown[|1,pm+1 \ N,p|] = Xown[|1,pm+1 \ N,p|] :* X[.,p+1]
        if (pm>0) rm_all = exp(X[|1,1 \ N,pm|]*beta[|1 \ pm|])
        else      rm_all = J(N,1,1)
    }
    else if (p>0 & (vcemode==1 | vcemode==2)) {
        real vector etasens
        etasens = X*beta :+ offset
        rowDbar1_all = J(N,p,0)
        rowSbar1_all = J(N,p,0)
        infotot = J(p,p,0)
        for (s=1; s<=S; s++) {
            real vector ridx5
            ridx5 = asarray(strat_rows, s)
            if (rows(ridx5)==0) continue;
            real vector t0sn, tsn, dsn, wtsn, etasn
            t0sn = t0[ridx5]; tsn = t[ridx5]; dsn = d[ridx5]; wtsn = wt[ridx5]
            etasn = etasens[ridx5]

            real vector score_s4, rowH0diff_s4
            real matrix info_s4, rowDbar1_s4, rowSbar1_s4
            real scalar pl_ll_s4
            stcoxem_stratum_pass(X[ridx5,.], t0sn, tsn, dsn, wtsn, etasn, 1,
                score_s4, info_s4, pl_ll_s4, rowH0diff_s4, rowDbar1_s4, rowSbar1_s4)

            infotot = infotot + info_s4
            rowDbar1_all[ridx5,.] = rowDbar1_s4
            rowSbar1_all[ridx5,.] = rowSbar1_s4
        }
    };

    // ---- Covariance for beta AND theta: joint Louis (1982) EM correction.
    //      l_com = sum_i log f_gamma(u_i;theta) + PL(beta; offset=log u), so
    //      the beta/theta COMPLETE-information cross term is exactly zero.
    //      theta's own missing-information piece is exact (Gamma moments of
    //      u_i|data); beta's piece and the beta-theta cross term use a
    //      first-order (delta-method) linearization of the partial-
    //      likelihood score in u around its posterior mean, via the
    //      per-cluster sensitivity dS_beta/du_i built from rowDbar1_all/
    //      H0diff_all.
    //      KNOWN, EXPLAINED (rev 26/31): theta's oim/robust SE sits ~13-20%
    //      below -stcox-/bootstrap/frailtyEM because the decomposition
    //      treats the nonparametric Breslow baseline as known (semiparametric
    //      information deficit; Louis 1982, Gill 1989, Nielsen et al. 1992).
    //      Ctt/Mtt were re-derived three times and proven exactly correct at
    //      EM convergence (via the theta M-step stationarity identity), so
    //      this is NOT a coding bug. Use plse (default), plci or bootstrap
    //      for theta's SE. Beta's oim SE matches -stcox- to ~1.6%.
    if (p>0) {
        st_matrix("stcoxem_b", beta')
        st_matrixcolstripe("stcoxem_b", cstripe)
    }
    else {
        st_matrix("stcoxem_b", J(1,0,.))
    };

    if (vcemode==1 | vcemode==2) {
        real scalar a2, gp2, Ctt, Mtt, ai, bi, kk
        real vector missing_i, r0
        real matrix infl_clust, Cbb, Mbb, Mbt, Ijoint, Vjoint

        a2 = 1/theta
        if (a2 > 1e4) gp2 = -0.5 - 1/(6*a2) + 1/(30*a2^3)
        else          gp2 = a2 - trigamma(a2)*a2^2;
        Ctt = -(sum(Wi)/theta^2) * gp2

        missing_i = J(G,1,.)
        for (kk=1; kk<=G; kk++) {
            ai = Di[kk] + a2
            bi = Hi[kk] + a2
            missing_i[kk] = ai/bi^2 - 2/bi + trigamma(ai)
        }
        // Mtt = Var(complete-data score | data) = sum_i Wi*Var(score_i|data):
        // weight Wi = Wi independent copies of the group (rev 41; test t7).
        Mtt = (1/theta^4) * sum(Wi :* missing_i)

        if (p>0) {
            // per-record sensitivity dS_beta/du_i, summed by cluster
            // (deliberately WITHOUT the offset -- it is a derivative wrt u)
            real matrix infl_rec
            if (q>0) {
                r0       = wt :* rm_all
                infl_rec = r0 :* (rowDbar1_all - XH_all)
            }
            else {
                r0       = wt :* exp(X*beta)
                infl_rec = r0 :* (rowDbar1_all - X:*H0diff_all)
            }
            infl_clust = J(G,p,0)
            for (r=1; r<=N; r++) {
                infl_clust[gidx[r],.] = infl_clust[gidx[r],.] + infl_rec[r,.]
            }

            Cbb = infotot
            Mbb = J(p,p,0)
            Mbt = J(p,1,0)
            for (kk=1; kk<=G; kk++) {
                ai = Di[kk] + a2
                bi = Hi[kk] + a2
                Mbb = Mbb + (ai/bi^2)/Wi[kk] * (infl_clust[kk,.]' * infl_clust[kk,.])
                Mbt = Mbt + (1/theta^2)*(ai/bi^2 - 1/bi) * infl_clust[kk,.]'
            }

            Ijoint = J(p+1,p+1,.)
            Ijoint[1::p, 1::p] = Cbb - Mbb
            Ijoint[1::p, p+1]  = -Mbt
            Ijoint[p+1, 1::p]  = (-Mbt)'
            Ijoint[p+1, p+1]   = Ctt - Mtt

            Vjoint = invsym(Ijoint)
            Vbeta  = Vjoint[1::p, 1::p]
            if (Vjoint[p+1,p+1] > 0) se_theta = sqrt(Vjoint[p+1,p+1])
            else                     se_theta = .;

            // theta SE ignoring beta-theta coupling, and the Schur complement
            // term that couples them; kept in e() for inspection, not printed.
            real scalar se_theta_naive, schur_term
            if (Ctt - Mtt > 0) se_theta_naive = sqrt(1/(Ctt-Mtt))
            else               se_theta_naive = .;
            schur_term = Mbt' * invsym(Cbb - Mbb) * Mbt
            st_numscalar("r(se_theta_naive)", se_theta_naive)
            st_numscalar("r(schur_term)", schur_term)

            st_matrix("stcoxem_V", Vbeta)
            st_matrixcolstripe("stcoxem_V", cstripe)
            st_matrixrowstripe("stcoxem_V", cstripe)
        }
        else {
            if (Ctt - Mtt > 0) se_theta = sqrt(1/(Ctt-Mtt))
            else               se_theta = .;
        };
        st_numscalar("r(se_theta)", se_theta)

        // vce(robust): cluster-robust (Lin & Wei 1989 style) sandwich for
        // beta from the per-record score residual
        //   U_r = wt_r*d_r*(x_r - Sbar1(t_r))                              [event term]
        //       + wt_r*exp(x_r'b+offset_r)*[rowDbar1_r - x_r*rowH0diff_r]  [at-risk term]
        // REV 38: the at-risk term uses the hazard INCLUDING the frailty
        // offset (r0_robust); infl_rec above (no offset) is a different
        // object -- a derivative wrt u -- and stays untouched for Mbb.
        // REV 48: scores summed by vce cluster (clusvar; default = the
        // shared() groups, i.e. vce(robust)) and the sandwich multiplied by
        // Gc/(Gc-1), Stata's small-sample factor for cluster-robust VCEs.
        // The model-based (oim) V is kept as V_modelbased (stcox convention).
        real scalar Gc
        real vector cgidx
        if (vcemode == 2 & clusvar != "") cgidx = stcoxem_group(st_data(., clusvar, touse), Gc)
        else {
            cgidx = gidx
            Gc = G
        };
        if (vcemode == 2) st_numscalar("r(N_clust_vce)", Gc);
        if (vcemode == 2 & p>0) {
            real matrix Ucluster, Bread, Meat, eventterm, atriskterm, Utot
            real vector r0_robust
            st_matrix("stcoxem_Vmb", Vbeta)
            if (q>0) {
                r0_robust  = wt :* rm_all :* exp(offset)
                eventterm  = (wt :* d) :* (Xown - rowSbar1_all)
                atriskterm = r0_robust :* (rowDbar1_all - XH_all)
            }
            else {
                r0_robust  = wt :* exp(X*beta :+ offset)
                eventterm  = (wt :* d) :* (X - rowSbar1_all)
                atriskterm = r0_robust :* (rowDbar1_all - X:*H0diff_all)
            }
            Utot       = eventterm + atriskterm
            Ucluster   = J(Gc,p,0)
            for (r=1; r<=N; r++) {
                Ucluster[cgidx[r],.] = Ucluster[cgidx[r],.] + Utot[r,.]
            }
            Bread = invsym(infotot)
            Meat  = cross(Ucluster, Ucluster)
            Vbeta = (Gc/(Gc-1)) * (Bread * Meat * Bread)
            st_matrix("stcoxem_V", Vbeta)
            st_matrixcolstripe("stcoxem_V", cstripe)
            st_matrixrowstripe("stcoxem_V", cstripe)
        };
    }
    else if (vcemode == 3) {
        // ---- vce(bootstrap) (rev 17): nonparametric CLUSTER bootstrap over
        //      shared() groups. G clusters drawn with replacement, each
        //      DRAWN SLOT getting a fresh cluster id (like Stata's
        //      "bootstrap, cluster() idcluster()"). Each replicate calls
        //      stcoxem_em_core silently, cold-started by default (rev 24;
        //      bswarmstart opts into a warm start). ----
        real scalar rep, nboot_used, theta_r, iter_r, converged_r, n_par
        real scalar theta_bar
        string scalar rng0
        real matrix par
        real vector draw, beta_r
        real vector theta_reps, beta_bar_row
        real matrix beta_reps, beta_centered
        real scalar showprog, prog_every
        real scalar n_maxiter, n_badtheta, n_badbeta, sum_iter
        real vector theta_all, iter_all, outcome_all
        real matrix beta_all
        real vector bord
        real matrix binfo

        if (bsseed >= 0) rseed(bsseed)

        theta_reps = J(reps,1,.)
        beta_reps  = J(reps, (p>0 ? p : 1), .)
        nboot_used = 0
        n_maxiter  = 0
        n_badtheta = 0
        n_badbeta  = 0
        sum_iter   = 0
        // raw per-replicate results (rev 23); outcome codes:
        // 1=usable, 2=hit maxiter, 3=invalid theta, 4=invalid beta
        theta_all   = J(reps,1,.)
        iter_all    = J(reps,1,.)
        outcome_all = J(reps,1,.)
        beta_all    = J(reps, (p>0 ? p : 1), .)

        showprog = (dolog | dodots)
        prog_every = max((1, floor(reps/10)))
        if (showprog) printf("  Bootstrap replications (%g): ", reps)

        // parallel(): the worker processes run first, on the same draws; then
        // the generator goes back, and the loop below draws again and computes
        // only what they left. par: (finished, theta, iter, converged, worker, beta)
        par = J(reps, 1, 0)
        if (st_local("par_dir") != "") {
            rng0 = rngstate()
            par = stcoxem_par_run(st_local("par_dir"), reps, showprog, prog_every,
                t0, t, d, wt, gidx, G, strat, S, X, p, zbar, maxiter, coxiter,
                tol, ltol, accelmode, usebswarm, beta, theta)
            rngstate(rng0)
        }
        n_par = sum(par[.,1])
        if (n_par < reps) {
            stcoxem_clusrows(gidx, bord, binfo)
            if (st_local("bs_procs") != "0") stata("quietly set processors 1")
        }

        for (rep=1; rep<=reps; rep++) {
            draw = ceil(runiform(G,1):*G)

            if (par[rep,1] == 1) {
                // finished by a worker process
                theta_r     = par[rep,2]
                iter_r      = par[rep,3]
                converged_r = par[rep,4]
                beta_r      = (p>0 ? par[|rep,6 \ rep,5+p|]' : J(0,1,.))
            }
            else {
                stcoxem_boot_rep(draw, bord, binfo, G, t0, t, d, wt, strat, S, X, p, zbar,
                    maxiter, coxiter, tol, ltol, accelmode,
                    (usebswarm ? beta : J(p,1,0)), (usebswarm ? theta : 0.5),
                    beta_r, theta_r, iter_r, converged_r)
            }

            sum_iter = sum_iter + iter_r
            theta_all[rep] = theta_r
            iter_all[rep]  = iter_r
            if (p>0 & !hasmissing(beta_r)) beta_all[rep,.] = beta_r'
            if (theta_r>=. | theta_r<=0) {
                n_badtheta++
                outcome_all[rep] = 3
            }
            else if (p>0 & hasmissing(beta_r)) {
                n_badbeta++
                outcome_all[rep] = 4
            }
            else if (converged_r != 1) {
                n_maxiter++
                outcome_all[rep] = 2
            }
            else {
                nboot_used++
                theta_reps[nboot_used] = theta_r
                if (p>0) beta_reps[nboot_used,.] = beta_r'
                outcome_all[rep] = 1
            };

            if (showprog & par[rep,1] != 1) {
                // displayflush() so dots appear one at a time
                printf(".")
                if (n_par==0 & mod(rep,prog_every)==0 & rep!=reps) printf(" %3.0f%%", 100*rep/reps)
                displayflush()
            }
        }
        if (showprog) printf(" 100%%\n")
        if (n_par < reps & st_local("bs_procs") != "0") {
            stata("quietly set processors " + st_local("bs_procs"))
        }

        real scalar avg_iter
        avg_iter = sum_iter / reps
        printf("  Average EM iterations per bootstrap replicate = %6.1f" +
               " (maxiter = %g)\n", avg_iter, maxiter)

        if (nboot_used < 2) {
            // the ado stops with r(498) (rev 58)
            se_theta = .
            if (p>0) Vbeta = J(p,p,.)
        }
        else {
            theta_reps = theta_reps[1::nboot_used]
            theta_bar  = mean(theta_reps)
            se_theta   = sqrt( sum((theta_reps :- theta_bar):^2) / (nboot_used-1) )
            if (p>0) {
                beta_reps     = beta_reps[1::nboot_used,.]
                beta_bar_row  = mean(beta_reps)
                beta_centered = beta_reps :- beta_bar_row
                Vbeta = (beta_centered' * beta_centered) / (nboot_used-1)
            }
        }
        if (nboot_used < reps) {
            printf("  Bootstrap outcomes: %g usable, %g hit maxiter without" +
                   " converging, %g had an invalid theta, %g had an invalid" +
                   " beta component.\n", nboot_used, n_maxiter, n_badtheta, n_badbeta)
        }

        st_numscalar("r(se_theta)", se_theta)
        st_numscalar("r(boot_reps)", reps)
        st_numscalar("r(boot_reps_used)", nboot_used)
        st_numscalar("r(boot_reps_maxiter)", n_maxiter)
        st_numscalar("r(boot_reps_badtheta)", n_badtheta)
        st_numscalar("r(boot_reps_badbeta)", n_badbeta)
        st_numscalar("r(boot_avg_iter)", avg_iter)
        st_numscalar("r(boot_reps_parallel)", n_par)
        st_numscalar("r(boot_workers)", 0)
        if (n_par > 0) st_numscalar("r(boot_workers)", rows(uniqrows(select(par[.,5], par[.,1]))))
        st_matrix("boot_theta_all", theta_all)
        st_matrix("boot_iter_all", iter_all)
        st_matrix("boot_outcome_all", outcome_all)
        if (p>0) {
            st_matrix("boot_beta_all", beta_all)
            st_matrixcolstripe("boot_beta_all", cstripe)
        }
        if (p>0) {
            st_matrix("stcoxem_V", Vbeta)
            st_matrixcolstripe("stcoxem_V", cstripe)
            st_matrixrowstripe("stcoxem_V", cstripe)
        }
    };

    // ---- mean cumulative baseline hazard: SUM each subject's record-level
    //      increments, THEN average across subjects (not records) ----
    real scalar H0mean
    real vector H0_subj
    // rev 47a: baseline back from x = xbar to x = 0
    // (1.1.0, tvc(): em_core's H0diff_all is already at the original z = 0)
    if (q>0) {
        if (pm>0) H0diff_all = H0diff_all :* exp(-(xbar*beta[|1 \ pm|]))
    }
    else if (p>0) H0diff_all = H0diff_all :* exp(-(xbar*beta))
    H0_subj = J(GS,1,0)
    for (r=1; r<=N; r++) {
        H0_subj[sgidx[r]] = H0_subj[sgidx[r]] + H0diff_all[r]
    }
    H0mean = mean(H0_subj)
    st_store(., genvar, touse, H0diff_all)
    if (ufvar != "") st_store(., ufvar, touse, exp(offset))

    st_numscalar("r(theta)", theta)
    st_numscalar("r(ll)", ll)
    st_numscalar("r(N_orig)", N)
    st_numscalar("r(N_subj)", GS)
    st_numscalar("r(N_clust)", G)
    st_numscalar("r(H0mean)", H0mean)
    st_numscalar("r(iter)", iter<=maxiter ? iter : maxiter)
    st_numscalar("r(converged)", converged)

    // ---- memory footprint estimate (lower bound, not peak RSS) ----
    real scalar mem_bytes
    mem_bytes = 8 * (rows(X)*cols(X) + 6*N)
    if ((vcemode==1 | vcemode==2) & p>0) mem_bytes = mem_bytes + 8*3*N*p;
    if (vcemode==3 & p>0) mem_bytes = mem_bytes + 8*reps*p;
    st_numscalar("r(mem_est_mb)", mem_bytes / (1024*1024))
}

end
