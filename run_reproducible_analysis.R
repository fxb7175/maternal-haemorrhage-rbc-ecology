# run_reproducible_analysis.R
# Minimal reproducible code for the country-level ecological analysis.
# Input: data/analysis_input.csv
# Output: output/*.csv

rm(list = ls())

packages <- c("readr", "dplyr", "tidyr", "purrr", "broom")
to_install <- packages[!packages %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(packages, library, character.only = TRUE))

dir.create("output", showWarnings = FALSE, recursive = TRUE)

dat <- readr::read_csv("data/analysis_input.csv", show_col_types = FALSE)

core_cols <- c(
  "country",
  "iso3",
  "blood_data_coverage",
  "rbc_per_1000",
  "mh_deaths_per_1000_cases",
  "mh_incidence",
  "mh_deaths",
  "sdi"
)

missing_core_cols <- setdiff(core_cols, names(dat))
if (length(missing_core_cols) > 0) {
  stop("Missing required columns: ", paste(missing_core_cols, collapse = ", "))
}

indicator_cols <- c(
  "physician_density",
  "nurse_midwife_density",
  "hospital_bed_density",
  "skilled_birth_attendance"
)

for (col in indicator_cols) {
  if (!col %in% names(dat)) {
    dat[[col]] <- NA_real_
  }
}

analysis_dat <- dat %>%
  dplyr::filter(blood_data_coverage >= 80) %>%
  dplyr::filter(
    !is.na(rbc_per_1000),
    !is.na(mh_deaths_per_1000_cases),
    !is.na(mh_incidence),
    !is.na(sdi),
    rbc_per_1000 > 0,
    mh_deaths_per_1000_cases > 0,
    mh_incidence > 0
  )

rbc_cut <- stats::median(analysis_dat$rbc_per_1000, na.rm = TRUE)
fatality_cut <- stats::median(analysis_dat$mh_deaths_per_1000_cases, na.rm = TRUE)

group_levels <- c(
  "Low red-cell / High fatality",
  "High red-cell / High fatality",
  "Low red-cell / Low fatality",
  "High red-cell / Low fatality"
)

sdi_levels <- c(
  "Low SDI tertile",
  "Middle SDI tertile",
  "High SDI tertile"
)

analysis_dat <- analysis_dat %>%
  dplyr::mutate(
    mismatch_group = dplyr::case_when(
      rbc_per_1000 < rbc_cut & mh_deaths_per_1000_cases >= fatality_cut ~
        "Low red-cell / High fatality",
      rbc_per_1000 >= rbc_cut & mh_deaths_per_1000_cases >= fatality_cut ~
        "High red-cell / High fatality",
      rbc_per_1000 < rbc_cut & mh_deaths_per_1000_cases < fatality_cut ~
        "Low red-cell / Low fatality",
      rbc_per_1000 >= rbc_cut & mh_deaths_per_1000_cases < fatality_cut ~
        "High red-cell / Low fatality",
      TRUE ~ NA_character_
    ),
    sdi_tertile_num = dplyr::ntile(sdi, 3),
    sdi_tertile = dplyr::case_when(
      sdi_tertile_num == 1 ~ "Low SDI tertile",
      sdi_tertile_num == 2 ~ "Middle SDI tertile",
      sdi_tertile_num == 3 ~ "High SDI tertile",
      TRUE ~ NA_character_
    ),
    mismatch_group = factor(mismatch_group, levels = group_levels),
    sdi_tertile = factor(sdi_tertile, levels = sdi_levels)
  )

summary_info <- tibble::tibble(
  item = c(
    "Number of countries",
    "Red-cell availability median",
    "Fatality burden median"
  ),
  value = c(
    nrow(analysis_dat),
    rbc_cut,
    fatality_cut
  )
)

readr::write_csv(summary_info, "output/summary_info.csv")
readr::write_csv(analysis_dat, "output/analysis_dataset_with_groups.csv")

mismatch_counts <- analysis_dat %>%
  dplyr::count(mismatch_group, name = "n") %>%
  tidyr::complete(
    mismatch_group = factor(group_levels, levels = group_levels),
    fill = list(n = 0)
  )

readr::write_csv(mismatch_counts, "output/mismatch_group_counts.csv")

sdi_table <- analysis_dat %>%
  dplyr::count(sdi_tertile, mismatch_group, name = "n") %>%
  dplyr::group_by(sdi_tertile) %>%
  dplyr::mutate(percent = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  tidyr::complete(
    sdi_tertile = factor(sdi_levels, levels = sdi_levels),
    mismatch_group = factor(group_levels, levels = group_levels),
    fill = list(n = 0, percent = 0)
  )

readr::write_csv(sdi_table, "output/sdi_mismatch_table.csv")

sdi_matrix <- xtabs(n ~ sdi_tertile + mismatch_group, data = sdi_table)

chi_main <- stats::chisq.test(sdi_matrix)
chi_mc <- stats::chisq.test(sdi_matrix, simulate.p.value = TRUE, B = 10000)

cramers_v <- sqrt(
  as.numeric(chi_main$statistic) /
    (sum(sdi_matrix) * (min(dim(sdi_matrix)) - 1))
)

sdi_test_result <- tibble::tibble(
  chisq = as.numeric(chi_main$statistic),
  df = as.numeric(chi_main$parameter),
  p_value = chi_main$p.value,
  monte_carlo_p_value = chi_mc$p.value,
  cramers_v = cramers_v
)

readr::write_csv(sdi_test_result, "output/sdi_chisq_result.csv")

fit_add_one <- function(indicator_col, indicator_label) {
  tmp <- analysis_dat %>%
    dplyr::select(
      mh_deaths_per_1000_cases,
      rbc_per_1000,
      dplyr::all_of(indicator_col)
    ) %>%
    tidyr::drop_na() %>%
    dplyr::filter(
      mh_deaths_per_1000_cases > 0,
      rbc_per_1000 > 0,
      .data[[indicator_col]] > 0
    )

  if (nrow(tmp) < 5) {
    return(tibble::tibble(
      indicator = indicator_label,
      n = nrow(tmp),
      coverage_percent = 100 * nrow(tmp) / nrow(analysis_dat),
      base_adjusted_r2 = NA_real_,
      add_one_adjusted_r2 = NA_real_,
      delta_adjusted_r2 = NA_real_,
      partial_r2 = NA_real_,
      direction = NA_character_,
      beta = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_
    ))
  }

  tmp <- tmp %>%
    dplyr::mutate(
      y = log10(mh_deaths_per_1000_cases),
      x_rbc = log10(rbc_per_1000),
      x_indicator = log10(.data[[indicator_col]])
    )

  base_model <- stats::lm(y ~ x_rbc, data = tmp)
  add_model <- stats::lm(y ~ x_rbc + x_indicator, data = tmp)

  add_tidy <- broom::tidy(add_model, conf.int = TRUE) %>%
    dplyr::filter(term == "x_indicator")

  beta_value <- add_tidy$estimate[1]

  tibble::tibble(
    indicator = indicator_label,
    n = nrow(tmp),
    coverage_percent = 100 * nrow(tmp) / nrow(analysis_dat),
    base_adjusted_r2 = summary(base_model)$adj.r.squared,
    add_one_adjusted_r2 = summary(add_model)$adj.r.squared,
    delta_adjusted_r2 =
      summary(add_model)$adj.r.squared - summary(base_model)$adj.r.squared,
    partial_r2 =
      (stats::deviance(base_model) - stats::deviance(add_model)) /
      stats::deviance(base_model),
    direction = dplyr::if_else(beta_value < 0, "Inverse", "Positive"),
    beta = beta_value,
    ci_low = add_tidy$conf.low[1],
    ci_high = add_tidy$conf.high[1],
    p_value = add_tidy$p.value[1]
  )
}

indicator_map <- tibble::tribble(
  ~indicator_col,              ~indicator_label,
  "physician_density",         "Physicians",
  "nurse_midwife_density",     "Nurses and midwives",
  "hospital_bed_density",      "Hospital beds",
  "skilled_birth_attendance",  "Births attended by skilled health staff"
)

add_one_results <- purrr::map2_dfr(
  indicator_map$indicator_col,
  indicator_map$indicator_label,
  fit_add_one
) %>%
  dplyr::arrange(dplyr::desc(delta_adjusted_r2))

readr::write_csv(add_one_results, "output/add_one_model_results.csv")

low_high_dat <- analysis_dat %>%
  dplyr::filter(mismatch_group == "Low red-cell / High fatality")

get_benchmark <- function(target_iso3) {
  target <- low_high_dat %>%
    dplyr::filter(iso3 == target_iso3) %>%
    dplyr::slice(1)

  pool <- analysis_dat %>%
    dplyr::filter(
      iso3 != target_iso3,
      mh_deaths_per_1000_cases < fatality_cut,
      rbc_per_1000 >= target$rbc_per_1000
    )

  selected <- NULL

  for (window in c(0.05, 0.10, 0.15)) {
    candidate <- pool %>%
      dplyr::filter(abs(sdi - target$sdi) <= window)

    if (nrow(candidate) >= 5) {
      selected <- candidate
      break
    }
  }

  if (is.null(selected)) {
    selected <- pool %>%
      dplyr::mutate(sdi_distance = abs(sdi - target$sdi)) %>%
      dplyr::arrange(sdi_distance) %>%
      dplyr::slice_head(n = min(5, nrow(.)))
  }

  if (nrow(selected) == 0) {
    benchmark_burden <- NA_real_
    comparator_n <- 0
  } else {
    benchmark_burden <- stats::median(
      selected$mh_deaths_per_1000_cases,
      na.rm = TRUE
    )
    comparator_n <- nrow(selected)
  }

  annual_excess_burden <- max(
    target$mh_deaths_per_1000_cases - benchmark_burden,
    0,
    na.rm = TRUE
  )

  annual_excess_deaths <- annual_excess_burden *
    target$mh_incidence / 1000

  tibble::tibble(
    country = target$country,
    iso3 = target$iso3,
    sdi = target$sdi,
    observed_rbc_per_1000 = target$rbc_per_1000,
    observed_burden = target$mh_deaths_per_1000_cases,
    benchmark_burden = benchmark_burden,
    comparator_n = comparator_n,
    annual_excess_burden = annual_excess_burden,
    mh_incidence = target$mh_incidence,
    annual_excess_deaths = annual_excess_deaths,
    projected_cumulative_excess_deaths_2019_2030 = annual_excess_deaths * 12,
    potential_reduction_percent =
      100 * annual_excess_burden / target$mh_deaths_per_1000_cases
  )
}

benchmark_results <- purrr::map_dfr(
  low_high_dat$iso3,
  get_benchmark
) %>%
  dplyr::arrange(dplyr::desc(projected_cumulative_excess_deaths_2019_2030))

readr::write_csv(benchmark_results, "output/benchmark_scenario_results.csv")

sink("output/session_info.txt")
print(sessionInfo())
sink()

message("Analysis completed. Outputs are saved in the output/ folder.")
