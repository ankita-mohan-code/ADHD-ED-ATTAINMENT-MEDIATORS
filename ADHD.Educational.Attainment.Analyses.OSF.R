library(lavaan)
library(dplyr)
library(knitr)

fmt_p <- function(p) ifelse(p < .001, "<.001", sprintf("%.3f", p))
fmt3  <- function(x) sprintf("%.3f", x)
fmt_ci <- function(lo, hi) sprintf("[%.3f, %.3f]", lo, hi)

wald_ci <- function(est, se) c(est - 1.96 * se, est + 1.96 * se)

pool_sd <- function(sd_mz, sd_dz, n_mz, n_dz) {
  sqrt(((n_mz - 1) * sd_mz^2 + (n_dz - 1) * sd_dz^2) / (n_mz + n_dz - 2))
}

boot_n <- 5000L
set.seed(20261013)


CM <- read.csv(Sys.getenv("MTFS_DATA_PATH", "Prepared_MTFS.csv"))
required <- c("ID", "IDYRFAM", "ZYGOSITY", "IDSEX", "Cohort", "SEScomposite",
              "ADH0D1_SX_combined", "ED_DEG", "GRADES_TR", "ATTITUD_TR",
              "BPEERS_TR", "GPEERS_TR", "school_discipline_NT0")
stopifnot(all(required %in% names(CM)), !anyNA(CM$ID),
          !anyNA(CM$IDYRFAM), !anyDuplicated(CM$ID),
          all(CM$ZYGOSITY %in% c(1, 2)))
CM_grouped <- CM %>% group_by(IDYRFAM) %>%
  filter(n() == 2L) %>% ungroup()

CM_grouped <- CM_grouped %>%
  mutate(
    adhd_continuous        = ADH0D1_SX_combined,
    educational_attainment = ED_DEG,
    gpa_mediator_raw       = GRADES_TR,
    academic_attitude_raw  = ATTITUD_TR,
    antisocial_peers_raw   = BPEERS_TR,
    prosocial_peers_raw    = GPEERS_TR,
    school_discipline_raw  = school_discipline_NT0,
    family_ses             = SEScomposite
  )

pair_mean <- function(x) {
  if (length(x) != 2L || anyNA(x)) return(NA_real_)
  mean(x)
}

CM_grouped <- CM_grouped %>%
  group_by(IDYRFAM) %>%
  mutate(
    adhd_continuous_within = adhd_continuous - pair_mean(adhd_continuous),
    gpa_within_raw = gpa_mediator_raw - pair_mean(gpa_mediator_raw),
    attitude_within_raw = academic_attitude_raw - pair_mean(academic_attitude_raw),
    antisoc_peers_within_raw = antisocial_peers_raw - pair_mean(antisocial_peers_raw),
    prosoc_peers_within_raw = prosocial_peers_raw - pair_mean(prosocial_peers_raw),
    school_discipline_within_raw = school_discipline_raw - pair_mean(school_discipline_raw),
    edu_within = educational_attainment - pair_mean(educational_attainment)
  ) %>% ungroup()

CM_grouped <- CM_grouped %>% filter(!is.na(educational_attainment))
key_vars <- c("adhd_continuous", "educational_attainment", "family_ses",
              "IDSEX", "Cohort", "ZYGOSITY", "IDYRFAM")

wf_vars <- c(adhd = "adhd_continuous_within", edu = "edu_within",
             gpa = "gpa_within_raw", attitude = "attitude_within_raw",
             antisoc = "antisoc_peers_within_raw", prosoc = "prosoc_peers_within_raw",
             school_discipline = "school_discipline_within_raw")

mz <- CM_grouped %>% filter(ZYGOSITY == 1)
dz <- CM_grouped %>% filter(ZYGOSITY == 2)

pooled_wf_sds <- sapply(wf_vars, function(v) {
  pool_sd(sd(mz[[v]], na.rm = TRUE), sd(dz[[v]], na.rm = TRUE),
          sum(!is.na(mz[[v]])), sum(!is.na(dz[[v]])))
})

total_sample_sds <- c(
  adhd   = sd(CM_grouped$adhd_continuous, na.rm = TRUE),
  edu    = sd(CM_grouped$educational_attainment, na.rm = TRUE),
  prosoc = sd(CM_grouped$prosocial_peers_raw, na.rm = TRUE)
)

mediators_config <- data.frame(
  name        = c("Academic Performance", "Academic Motivation", "Antisocial Peers",
                  "Prosocial Peers", "School Suspensions"),
  raw_var     = c("gpa_mediator_raw", "academic_attitude_raw", "antisocial_peers_raw",
                  "prosocial_peers_raw", "school_discipline_raw"),
  within_var  = c("gpa_within_raw", "attitude_within_raw", "antisoc_peers_within_raw",
                  "prosoc_peers_within_raw", "school_discipline_within_raw"),
  sd_key      = c("gpa", "attitude", "antisoc", "prosoc", "school_discipline"),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(mediators_config))) {
  total_sample_sds[mediators_config$sd_key[i]] <-
    sd(CM_grouped[[mediators_config$raw_var[i]]], na.rm = TRUE)
}
zygosity_sds <- list(MZ = sapply(wf_vars, function(v) sd(mz[[v]], na.rm = TRUE)),
                     DZ = sapply(wf_vars, function(v) sd(dz[[v]], na.rm = TRUE)))

model_ns <- bind_rows(lapply(seq_len(nrow(mediators_config)), function(i) {
  m <- mediators_config[i, ]
  ind_vars <- c(key_vars, m$raw_var)
  wf_required <- c("adhd_continuous_within", "edu_within", m$within_var)
  cc <- complete.cases(CM_grouped[, wf_required])
  data.frame(Mediator = m$name, Group = c("Individual", "Pooled", "DZ", "MZ"),
    Listwise_N = c(sum(complete.cases(CM_grouped[, ind_vars])), sum(cc),
      sum(cc & CM_grouped$ZYGOSITY == 2), sum(cc & CM_grouped$ZYGOSITY == 1)))
}))

individual_syntax <- function(m) sprintf("
  educational_attainment ~ c_path*adhd_continuous + b_path*%s + IDSEX + ZYGOSITY + Cohort + family_ses
  %s ~ a_path*adhd_continuous + IDSEX + ZYGOSITY + Cohort + family_ses
  indirect := a_path*b_path
", m, m)

within_syntax <- function(w, free = FALSE) {
  labels <- function(x) {
    if (free) sprintf("c(%s_mz,%s_dz)", x, x) else sprintf("c(%s,%s)", x, x)
  }
  paste0(
    "edu_within ~ ", labels("c_within"), "*adhd_continuous_within + ",
    labels("b_within"), "*", w, "\n",
    w, " ~ ", labels("a_within"), "*adhd_continuous_within\n",
    "edu_within ~~ c(v1,v2)*edu_within\n", w, " ~~ c(v3,v4)*", w, "\n",
    if (free) paste0("indirect_mz := a_within_mz*b_within_mz\n",
                    "indirect_dz := a_within_dz*b_within_dz\n") else "indirect_within := a_within*b_within\n")
}
fit_model <- function(syntax, d, grouped, robust = FALSE, bootstrap = FALSE) {
  args <- list(model = syntax, data = d, missing = "fiml", fixed.x = FALSE,
               estimator = if (robust) "MLR" else "ML")
  if (grouped) { args$group <- "ZYGOSITY"; args$group.label <- c("1", "2") }
  if (robust) {
    stopifnot(!bootstrap)
    args$cluster <- "IDYRFAM"
  } else if (bootstrap) {
    args$se <- "bootstrap"
    args$bootstrap <- boot_n
  } else {
    args$se <- "none"
    args$test <- "standard"
  }
  do.call(lavaan::sem, args)
}
zygosity_lrt <- function(constrained, free, label, expected_df) {
  if (!identical(lavInspect(constrained, "nobs"), lavInspect(free, "nobs")))
    stop("LRT models have different sample sizes: ", label)
  lt <- lavTestLRT(free, constrained, method = "standard")
  j <- nrow(lt)
  ans <- data.frame(Model = label, ChiSq = lt[j, "Chisq diff"],
    df = lt[j, "Df diff"], p = lt[j, "Pr(>Chisq)"])
  if (!isTRUE(ans$df == expected_df)) warning("Unexpected LRT df for ", label)
  ans
}
check_fit <- function(fit, name) {
  if (!lavInspect(fit, "converged")) stop("Model failed to converge: ", name)
  if (!lavInspect(fit, "post.check")) warning("Check model admissibility: ", name)
}

path_table <- function(mediator, group, fit, labs, boot_fit, scales, robust = FALSE) {
  pe <- parameterEstimates(boot_fit, boot.ci.type = "bca.simple")
  pe <- pe[match(labs, pe$label), ]
  se <- pe$se
  p <- pe$pvalue
  if (robust) {
    rp <- parameterEstimates(fit)
    rp <- rp[match(labs[1:3], rp$label), ]
    se[1:3] <- rp$se
    p[1:3] <- rp$pvalue
  }
  data.frame(Mediator = mediator, Group = group,
    Path = c("A", "B", "Direct", "Indirect"),
    B = unname(pe$est), beta = unname(pe$est * scales),
    SE = se, Lower = pe$ci.lower, Upper = pe$ci.upper, p = p,
    row.names = NULL)
}
scale_paths <- function(sds, key) {
  c(sds[["adhd"]]/sds[[key]], sds[[key]]/sds[["edu"]],
    sds[["adhd"]]/sds[["edu"]], sds[["adhd"]]/sds[["edu"]])
}
model_c_indiv <- '
  educational_attainment ~ c_path*adhd_continuous + IDSEX + ZYGOSITY + Cohort + family_ses
'
model_c_wf <- function(free = FALSE) {
  lab <- if (free) "c(c_within_mz,c_within_dz)" else "c(c_within,c_within)"
  paste0("edu_within ~ ", lab, "*adhd_continuous_within\n",
         "edu_within ~~ c(v1,v2)*edu_within\n")
}
fit_c_indiv <- fit_model(model_c_indiv, CM_grouped, FALSE, robust = TRUE)
fit_c_wf <- fit_model(model_c_wf(), CM_grouped, TRUE)
fit_c_wf_free <- fit_model(model_c_wf(TRUE), CM_grouped, TRUE)
for (f in list(fit_c_indiv, fit_c_wf, fit_c_wf_free)) check_fit(f, "Total effect")
lrt_results <- list(zygosity_lrt(fit_c_wf, fit_c_wf_free, "Total effect", 1L))
c_indiv <- subset(parameterEstimates(fit_c_indiv), label == "c_path")
c_indiv_ci <- wald_ci(c_indiv$est, c_indiv$se)
fit_c_wf_boot <- fit_model(model_c_wf(), CM_grouped, TRUE, bootstrap = TRUE)
check_fit(fit_c_wf_boot, "Within-pair total effect bootstrap")
c_wf_pe <- parameterEstimates(fit_c_wf_boot, boot.ci.type = "bca.simple")
c_wf_pe <- c_wf_pe[match("c_within", c_wf_pe$label), ]
c_wf <- c_wf_pe$est
total_effect_tbl <- data.frame(
  Model = c("Individual level", "Within pair"),
  B = c(c_indiv$est, c_wf),
  beta = c(c_indiv$est * total_sample_sds[["adhd"]] / total_sample_sds[["edu"]],
           c_wf * pooled_wf_sds[["adhd"]] / pooled_wf_sds[["edu"]]),
  SE = c(c_indiv$se, c_wf_pe$se),
  Lower = c(c_indiv_ci[1], c_wf_pe$ci.lower),
  Upper = c(c_indiv_ci[2], c_wf_pe$ci.upper),
  p = c(c_indiv$pvalue, c_wf_pe$pvalue))
print(kable(total_effect_tbl %>% mutate(B = fmt3(B), beta = fmt3(beta),
  CI = fmt_ci(Lower, Upper), p = fmt_p(p)) %>% select(Model, B, beta, CI, p),
  caption = "Total effects"))

ind_labs <- c("a_path", "b_path", "c_path", "indirect")
pooled_labs <- c("a_within", "b_within", "c_within", "indirect_within")
mz_labs <- c("a_within_mz", "b_within_mz", "c_within_mz", "indirect_mz")
dz_labs <- c("a_within_dz", "b_within_dz", "c_within_dz", "indirect_dz")
all_results <- vector("list", nrow(mediators_config))
model_ns$FIML_N <- NA_integer_
for (i in seq_len(nrow(mediators_config))) {
  m <- mediators_config[i, ]
  message("Fitting mediator: ", m$name)
  syn <- list(individual_syntax(m$raw_var),
              within_syntax(m$within_var),
              within_syntax(m$within_var, free = TRUE))
  f_ind <- fit_model(syn[[1]], CM_grouped, FALSE, robust = TRUE)
  f_pool <- fit_model(syn[[2]], CM_grouped, TRUE)
  f_free <- fit_model(syn[[3]], CM_grouped, TRUE)
  for (f in list(f_ind, f_pool, f_free)) check_fit(f, m$name)
  lrt_results[[i + 1L]] <- zygosity_lrt(f_pool, f_free, m$name, 3L)
  model_ns$FIML_N[model_ns$Mediator == m$name] <- c(
    sum(lavInspect(f_ind, "nobs")), sum(lavInspect(f_pool, "nobs")),
    rev(as.numeric(unlist(lavInspect(f_free, "nobs")))))
  f_ind_boot <- fit_model(syn[[1]], CM_grouped, FALSE, bootstrap = TRUE)
  f_pool_boot <- fit_model(syn[[2]], CM_grouped, TRUE, bootstrap = TRUE)
  f_free_boot <- fit_model(syn[[3]], CM_grouped, TRUE, bootstrap = TRUE)
  for (f in list(f_ind_boot, f_pool_boot, f_free_boot)) check_fit(f, m$name)
  all_results[[i]] <- list(
    individual = path_table(m$name, "Individual", f_ind, ind_labs, f_ind_boot,
                             scale_paths(total_sample_sds, m$sd_key), robust = TRUE),
    pooled = path_table(m$name, "Pooled", f_pool, pooled_labs, f_pool_boot,
                        scale_paths(pooled_wf_sds, m$sd_key)),
    stratified = bind_rows(
      path_table(m$name, "DZ", f_free, dz_labs, f_free_boot, scale_paths(zygosity_sds$DZ, m$sd_key)),
      path_table(m$name, "MZ", f_free, mz_labs, f_free_boot, scale_paths(zygosity_sds$MZ, m$sd_key)))
  )
}
add_fdr <- function(d) {
  d$p_FDR <- NA_real_
  ix <- d$Path == "Indirect"
  d$p_FDR[ix] <- p.adjust(d$p[ix], method = "BH")
  d
}
table2 <- add_fdr(bind_rows(lapply(all_results, `[[`, "individual")))
table3 <- add_fdr(bind_rows(lapply(all_results, `[[`, "pooled")))
table4 <- add_fdr(bind_rows(lapply(all_results, `[[`, "stratified")))
print_paths <- function(d, caption) {
  shown <- d %>% filter(Path != "Direct") %>%
    mutate(CI = fmt_ci(Lower, Upper), B = fmt3(B), beta = fmt3(beta),
           p = fmt_p(p), p_FDR = ifelse(is.na(p_FDR), "", fmt_p(p_FDR))) %>%
    select(Mediator, Group, Path, B, beta, CI, p, p_FDR)
  print(kable(shown, caption = caption))
}
zygosity_lrt_tbl <- bind_rows(lrt_results)
print(kable(zygosity_lrt_tbl, digits = 3, caption = "Zygosity likelihood ratio tests (conventional ML)"))
print(kable(model_ns, caption = "Listwise and FIML sample sizes"))
print_paths(table2, "Table 2. Individual-level mediation")
print_paths(table3, "Table 3. Pooled co-twin control mediation")
print_paths(table4, "Table 4. Zygosity-specific co-twin control mediation")

out_dir <- Sys.getenv("MTFS_RESULTS_DIR", "")
if (nzchar(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (nm in c("total_effect_tbl", "table2", "table3", "table4",
               "model_ns", "zygosity_lrt_tbl"))
    write.csv(get(nm), file.path(out_dir, paste0(nm, ".csv")), row.names = FALSE)
}
print(sessionInfo())
