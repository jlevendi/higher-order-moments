cls
*************************************************************
* Higher Order Moments and Employment Gaps
*************************************************************

clear all
set more off
set seed 2024

local threshold      = 120
local mean_ability   = 100
local var_A_variance = 125       /* Group A variance (variance case) */
local var_B_variance = 100       /* Group B variance (variance case) */
local n_threshold    = 1000000   /* sample size for threshold sims */
local n_reps         = 2000      /* MC replications for tournament */
local n_rounds       = 6000      /* hiring rounds per replication */
local team_size      = 10        /* firm size */

local sn_delta = -0.9085
local sn_omega = sqrt(100 / (1 - 2 * `sn_delta'^2 / c(pi)))
local sn_xi    = 100 - `sn_omega' * `sn_delta' * sqrt(2 / c(pi))

* Scaled t-distribution parameters
* For kurtosis = 3.2:  df = 4 + 6/(3.2-3) = 34
* t(df) has variance = df/(df-2), so scale to target variance:
*   scale = sqrt(target_var * (df-2) / df)

local t_df    = 34
local t_scale = sqrt(100 * (`t_df' - 2) / `t_df')



*************************************************************
* PART 1: THRESHOLD HIRING
*************************************************************

* 1a. Variance case

	* Analytical calculation
	local p_A = 1 - normal((`threshold' - `mean_ability') / sqrt(`var_A_variance'))
	local p_B = 1 - normal((`threshold' - `mean_ability') / sqrt(`var_B_variance'))
	local pctB_var_thresh = `p_B' / (`p_A' + `p_B')

	di "  P(A >= `threshold') = " %6.4f `p_A' " = " %5.2f `p_A'*100 "%"
	di "  P(B >= `threshold') = " %6.4f `p_B' " = " %5.2f `p_B'*100 "%"
	di "  Pct B hired = " %6.3f `pctB_var_thresh' " (analytical)"


* 1b. Skewness case (simulation) 

	drop _all
	set obs `n_threshold'

	* Group A: standard normal (skewness=0)
	gen A = rnormal(`mean_ability', sqrt(`var_B_variance'))

	* Group B: skew-normal (skewness=-0.5)
	gen B = `sn_xi' + `sn_omega' * ///
		(`sn_delta' * abs(rnormal()) + sqrt(1 - `sn_delta'^2) * rnormal())

	quietly count if A >= `threshold'
	local count_A = r(N)
	quietly count if B >= `threshold'
	local count_B = r(N)

	local pctB_skew_thresh = `count_B' / (`count_A' + `count_B')

	di "  P(A >= `threshold') = " %5.2f `count_A'/`n_threshold'*100 "%"
	di "  P(B >= `threshold') = " %5.2f `count_B'/`n_threshold'*100 "%"
	di "  Pct B hired = " %6.3f `pctB_skew_thresh'


* 1c. Kurtosis case (simulation)

	drop _all
	set obs `n_threshold'

	* Group A: scaled t(34) -> kurtosis = 3.2
	gen A = `mean_ability' + `t_scale' * invt(`t_df', runiform())

	* Group B: normal -> kurtosis = 3.0
	gen B = rnormal(`mean_ability', sqrt(`var_B_variance'))

	quietly count if A >= `threshold'
	local count_A = r(N)
	quietly count if B >= `threshold'
	local count_B = r(N)

	local pctB_kurt_thresh = `count_B' / (`count_A' + `count_B')

	quietly{
	noi di "  P(A >= `threshold') = " %5.2f `count_A'/`n_threshold'*100 "%"
	noi di "  P(B >= `threshold') = " %5.2f `count_B'/`n_threshold'*100 "%"
	noi di "  Pct B hired = " %6.3f `pctB_kurt_thresh'
	}


quietly{
* Table 1
noi di _n _n "--- TABLE 1: Threshold Hiring Summary ---"
noi di "Moment       Group A    Group B    Pct B"
noi di "--------     -------    -------    -----"
noi di "Variance     125        100        " %5.2f `pctB_var_thresh'
noi di "Skewness     0          -0.5       " %5.2f `pctB_skew_thresh'
noi di "Kurtosis     3.2        3.0        " %5.2f `pctB_kurt_thresh'
}


*************************************************************
* PART 2: TOURNAMENT HIRING
*************************************************************

local total_per_group = `team_size' + `n_rounds'  /* 6010 */

* Loop over the three moment types
foreach moment_type in variance skewness kurtosis {

    * Create postfile for results
    capture postutil clear
    tempfile results_`moment_type'
    postfile buffer pctB using `results_`moment_type'', replace

    quietly {
        forvalues rep = 1/`n_reps' {

            if mod(`rep', 500)==0 noi di "  `moment_type' rep `rep'"

            drop _all
            set obs `=2*`total_per_group''
            gen isB = (_n > `total_per_group')

            * Generate abilities for both groups
            if "`moment_type'" == "variance" {
                gen ability = rnormal(100, sqrt(125))
                replace ability = rnormal(100, sqrt(100)) if isB
            }
            else if "`moment_type'" == "skewness" {
                gen ability = rnormal(100, sqrt(100))
                replace ability = `sn_xi' + `sn_omega' * ///
                    (`sn_delta' * abs(rnormal()) + ///
                    sqrt(1 - `sn_delta'^2) * rnormal()) if isB
            }
            else {  /* kurtosis */
                gen ability = 100 + `t_scale' * invt(`t_df', runiform())
                replace ability = rnormal(100, sqrt(100)) if isB
            }

            * Keep the top team_size
            gen neg_ability = -ability
            sort neg_ability
            keep in 1/`team_size'
            drop neg_ability

            summarize isB, meanonly
            post buffer (r(mean))
        }
    }

    postclose buffer

    * Load results and display
    use `results_`moment_type'', clear

    di "`=upper("`moment_type'")': "
    summarize pctB
    local mean_`moment_type' = r(mean)

    * Distribution table
    gen pct_bin = round(pctB, 0.1)
    tab pct_bin

    di ""
}

quietly{
* --- Table 2 ---
noi di _n "--- TABLE 2: Tournament Hiring Summary ---"
noi di "Moment       Group A    Group B    Pct B"
noi di "--------     -------    -------    -----"
noi di "Variance     125        100        " %6.3f `mean_variance'
noi di "Skewness     0          -0.5       " %6.3f `mean_skewness'
noi di "Kurtosis     3.2        3.0        " %6.3f `mean_kurtosis'
noi di "Note: `n_reps' MC replications of `n_rounds' time periods each."
}

