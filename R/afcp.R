
#' Estimates AFCPs from a cjoint object
#'
#' This estimates the Average Feature Choice Probability (AFCP) for a given attribute and level combination
#' using the output from an amce object returned by the cjoint package
#'
#' Estimates are differences in means within tasks, computed from the data in `cjointobj`; the `design` and
#' `weights` passed to `cjoint::amce()` are not stored in `cjointobj` and so are not used, and survey weights are not
#' supported. The tests of direct versus indirect preferences assume `attribute` is randomized independently of the
#' other attributes. If its randomization is restricted (e.g. some of its levels cannot appear with certain levels of
#' another attribute), each pairwise AFCP averages over a different distribution of the other attributes, and direct
#' and indirect preferences can differ even when preferences are transitive.
#'
#' @import cjoint
#' @import dplyr
#' @import sandwich
#'
#' @param cjointobj Object of class `amce` returned by the `amce()` function in the `cjoint` package
#' @param respondent.id Character denoting the column identifying the unique respondent in the dataset from `cjointobj`
#' @param task.id Character denoting the column identifying the task/question in the dataset from `cjointobj`
#' @param profile.id Character denoting the column identifying the profile in each question in the dataset from `cjointobj` - this column should take on either 1 or 2 for a binary choice task
#' @param attribute Character denoting the attribute of interest
#' @param baseline Character denoting the level of the attribute to be used as the baseline. Default of `NULL` will pull the baseline from `cjointobj`.
#' @param ci Numeric between 0 and 1 denoting the size of the confidence interval to report for each afcp
#' @param vcov_type Character passed to the `type` argument of `sandwich::vcovCL()` for the cluster-robust (by respondent) variance. The default `"HC2"` is the CR2 (Bell-McCaffrey) estimator, as in `estimatr::lm_robust()`; `"HC1"` matches the standard errors from `cjoint::amce()`.
#'
#' @return A list containing three dataframes
#' - `afcp` - A dataframe containing estimated AFCPs relative to the selected baseline level.
#' - `wald` - A dataframe containing the results for the aggregate Wald test of the equivalence of direct and indirect preferences across all other levels
#' - `direct_indirect` - A dataframe containing the direct (AFCP) and indirect (difference in AFCPs) preference estimates across all other levels
#'
#' If `attribute` has only two levels there are no indirect comparisons, so `wald` and `direct_indirect` are `NULL`.
#' @export
#'
afcp <- function(cjointobj, respondent.id, task.id, profile.id, attribute, baseline = NULL, ci = .95, vcov_type = "HC2"){

  # Shared input checks and cleaning (see utils.R)
  setup <- afcp_setup(cjointobj, respondent.id, task.id, profile.id, attribute, baseline, ci)
  respondent.id <- setup$respondent.id
  task.id <- setup$task.id
  profile.id <- setup$profile.id
  attribute <- setup$attribute
  data <- setup$data
  choice.outcome <- setup$choice.outcome
  baseline <- setup$baseline
  attr_use <- setup$attr_use

  # For each non-baseline attribute, estimate the AFCP relative to the baseline.
  afcp_results <- list() # Store the estimates + p-values
  wald_tests <- list() # Combined wald tests for cycling
  wald_three_level <- list() # Three-level tests for each pair
  
  for (level in attr_use){
    # Make the data wide
    wide_data <- make.wide.data(indata=data, attr_var = attribute, level_a = level, level_b = baseline,
                                respondentID = respondent.id, choice = choice.outcome, qid = task.id, option = profile.id)

    # Check that a-b and every a-c and b-c comparison has tasks; otherwise the coefficients below don't line up
    pairs <- level_pairs(wide_data, level, baseline)

    # Get estimates - with a binary attribute a-b is the only comparison, so there is only an intercept
    afcp_formula <- if (pairs$L_other > 0) choose ~ treatment else choose ~ 1
    estimates <- lm(afcp_formula, data=wide_data) # respid = respondent ID from wide_data

    # Variance-covariance matrix
    var_cov <- sandwich::vcovCL(estimates, cluster = as.character(wide_data$respid), type = vcov_type) # as.character: vcovCL's HC2 is wrong when the cluster is a factor with unused levels

    # Get AFCPs from model
    afcp_est = c(estimates$coefficients[1])

    # Get standard errors
    afcp_se = sqrt(c(var_cov[1,1]))

    # Generate results matrix
    out_results <- data.frame(level = level, baseline = baseline, afcp = afcp_est, se = afcp_se)
    out_results$zstat <- (out_results$afcp - .5)/out_results$se
    out_results$pval <- 2*pnorm(-abs(out_results$zstat))


    out_results$conf_high <- afcp_est + abs(qnorm((1-ci)/2))*afcp_se
    out_results$conf_low <- afcp_est - abs(qnorm((1-ci)/2))*afcp_se
    out_results$conf_level <- ci


    rownames(out_results) <- NULL
    # Store the results for this level
    afcp_results[[level]] <- out_results

    # Wald test for AFCP-transitivity
    # AFCP(a,b) - 1/2 = AFCP(a,c) - AFCP(b,c)
    # \beta_0 - \beta_1 + \beta_2 = 1/2

    # Number of *other* levels
    L_other <- pairs$L_other

    # If there's more than two levels
    if (L_other > 0){

      # Names of the other levels, sorted in the same order as the coefficients
      other_levels <- pairs$other_levels

      #####
      # For each other level, test for direct vs. indirect equivalence.
      #####

      wald_threes <- list()
      for (next_L in 1:L_other){

        # Pull the coefficients for each of the three levels
        coef_sub <- estimates$coefficients[c(1, 1 + next_L, 1 + L_other + next_L)]

        # Do the same for the variance-covariance matrix
        vcov_sub <- var_cov[c(1, 1 + next_L, 1 + L_other + next_L),][,c(1, 1 + next_L, 1 + L_other + next_L)]

        # Constraint Mat
        CMat_3 <- matrix(nrow=1, ncol=3)
        CMat_3[1,] <- c(1, -1, 1)
        # Const equality
        c <- 1/2

        # Construct the wald test statistic
        wald_stat_3 <- t(CMat_3%*%coef_sub - c)%*%solve(CMat_3%*%vcov_sub%*%t(CMat_3))%*%(CMat_3%*%coef_sub - c)

        # Get a p-value
        wald_p_3 <- pchisq(wald_stat_3, 1, lower.tail = F)

        # Get AFCPs from model
        afcp_3_est = c(coef_sub[1], coef_sub[2] + coef_sub[1], coef_sub[3] + coef_sub[1])

        # Get standard errors
        afcp_3_se = sqrt(c(vcov_sub[1,1], vcov_sub[1,1] + vcov_sub[2,2] + 2*vcov_sub[1,2], vcov_sub[1,1] + vcov_sub[3,3] + 2*vcov_sub[1,3]))


        wald_threes[[other_levels[next_L]]] <- data.frame(level_a = level, level_b = baseline, level_c = other_levels[next_L], afcp_ab = afcp_3_est[1], afcp_ac = afcp_3_est[2], afcp_bc = afcp_3_est[3], 
                                                                se_afcp_ab = afcp_3_se[1],
                                                                se_afcp_ac = afcp_3_se[2],
                                                                se_afcp_bc = afcp_3_se[3],
                                                                direct = afcp_3_est[1] - .5, indirect = afcp_3_est[2] - afcp_3_est[3],
                                                                wald_stat = wald_stat_3, wald_p = wald_p_3)

      }

      wald_three_level[[level]] <- bind_rows(wald_threes)
      rownames(wald_three_level[[level]]) <- NULL

      #######
      ### Complete test
      ######

      # Constraint Mat
      CMat <- matrix(nrow=L_other, ncol=length(estimates$coefficients)) # L-2 constraints
      for (k in 1:L_other){
        CMat[k,] <- 0
        CMat[k,1] <- 1
        CMat[k,1 + k] <- -1
        CMat[k,1 + L_other + k] <- 1 # This works because of how we've arranged the levels - First level_a - level_c then level_b - level_c (same order of the Cs)
      }
      colnames(CMat) <- names(estimates$coefficients)
      # Const equality
      c <- rep(1/2, L_other)

      # Construct the wald test statistic
      wald_stat_all <- t(CMat%*%estimates$coefficients - c)%*%solve((CMat)%*%var_cov%*%t((CMat)))%*%(CMat%*%estimates$coefficients - c)

      # Get a p-value
      wald_p_all <- pchisq(wald_stat_all, L_other, lower.tail=F)
      wald_tests[[level]] <-  data.frame(level = level, baseline = baseline, L_other = L_other, wald_stat_all, wald_p_all)



    }
  }

  # Construct the output

  if (length(attr_use) > 1){
    afcp_estimates <- bind_rows(afcp_results)
    wald_batch <- bind_rows(wald_tests)

    return(list(attribute = attribute, baseline = baseline, afcp = afcp_estimates, wald = wald_batch, direct_indirect = bind_rows(wald_three_level)))
  }else{
    afcp_estimates <- bind_rows(afcp_results)
    return(list(attribute = attribute, baseline = baseline, afcp = afcp_estimates, wald = NULL, direct_indirect = NULL))

  }

}


#' Make the dataset wide from the default long to estimate AFCPs - drops all observations w/o level_a or level_b
#'
#' @param indata Dataframe containing the "long" dataset from `cjoint()`
#' @param attr_var Character name of the attribute to split on
#' @param level_a Character denoting the name of the first attribute level of interest
#' @param level_b Character denoting the name of the second attribute level of interest
#' @param respondentID Character denoting the column identifying the unique respondent
#' @param choice Character denoting the column identifying the binary choice outcome variable
#' @param qid Character denoting the question identifier
#' @param option Character denoting the identifier for each option/choice

#' @return A dataframe with the following columns:
#' - `respid` - Respondent identifier
#' - `qid` - Task/question identifier
#' - `choose` - An indicator for whether the profile with `val1` is selected in this task.
#' - `treatment` - Character concatenating the two levels of interest `val1` and `val2`
#' - `val1` - Level assigned to the attribute of interest for profile 1
#' - `val2` - Level assigned to the attribute of interest for profile 2
#'
#' @export

make.wide.data <- function(indata, attr_var, level_a, level_b, respondentID, choice, qid, option){

  # Get attribute, question, respondent, and answers
  sub <- indata[,c(attr_var, respondentID, choice, qid, option)]

  # Sanity checks
  # There must only be two options
  if (!setequal(unique(sub[[option]]), c(1,2))){ # setequal: identical() fails on integer ids or if profile 2 comes first
    stop("Error: Conjoint contains tasks with more than two profiles")
  }

  # Split
  sub1 <- sub[sub[[option]]==1,]
  sub2 <- sub[sub[[option]]==2,]
  names(sub1) <- c("val1", "respid", "choose1", "qid", "option")
  names(sub2) <- c("val2", "respid", "choose2", "qid", "option")

  # Merge sub2 to sub1
  sub_merge <- merge(sub1, sub2, by = c("respid", "qid"))

  # Restructure the data - drop if not contain either level_a or level_b
  sub_merge <- sub_merge %>% filter(.data$val1 %in% c(level_a, level_b) | .data$val2 %in% c(level_a, level_b))

  # Drop duplicated tasks
  sub_merge <- sub_merge %>% filter(.data$val1 != .data$val2)

  # Flip so that we get no AFCPs that are duplicated
  sub_final <- sub_merge

  # Flip so level_a is first and level_b is second
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$val1 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$val2
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$val2 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$val1
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$choose1 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$choose2
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$choose2 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) == level_b,]$choose1

  # Flip so any level_a is first
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$val1 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$val2
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$val2 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$val1
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$choose1 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$choose2
  sub_final[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$choose2 <- sub_merge[as.character(sub_merge$val2) == level_a & as.character(sub_merge$val1) != level_b,]$choose1

  # Flip so any level_b is first if level_a is not first
  sub_final[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$val1 <- sub_merge[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$val2
  sub_final[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$val2 <- sub_merge[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$val1
  sub_final[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$choose1 <- sub_merge[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$choose2
  sub_final[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$choose2 <- sub_merge[as.character(sub_merge$val2) == level_b & as.character(sub_merge$val1) != level_a,]$choose1

  # Make a joint treatment
  sub_final$treatment <- paste(sub_final$val1, sub_final$val2, sep=", ")

  # Reorder the joint treatment so A v. B is first, then all A third-comparisons and all B third-comparisons, each
  # sorted by the third level. Exact matches on val1 (the flips above put level_a, then level_b, first) rather than
  # grepl(), which also matched levels containing level_a or level_b as a substring (e.g. "5" in "50")
  other_a <- sort(unique(sub_final$val2[sub_final$val1 == level_a & sub_final$val2 != level_b]))
  other_b <- sort(unique(sub_final$val2[sub_final$val1 == level_b]))
  level_order <- c(paste(level_a, level_b, sep=", "),
                   if (length(other_a)) paste(level_a, other_a, sep=", "),
                   if (length(other_b)) paste(level_b, other_b, sep=", "))

  # Force into a factor
  sub_final$treatment <- factor(sub_final$treatment, levels = level_order)

  # Return it
  return(dplyr::select(sub_final, "respid", "qid", choose = "choose1", "treatment", "val1", "val2"))

}
