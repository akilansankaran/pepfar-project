# Mortality event studies with fitted trend breaks at each outcome's main break year,
# and the observed vs. no-break counterfactual deaths for the three outcomes
# Author: Rishad Vaghaiwalla
#
# Section 1 redraws the fit-check figure of trend_break_mortality.R (section 4), but each
# outcome's line breaks at the year used in the cost-effectiveness work instead of 2004:
#   under-5 2004    best-fitting year from the break-year sweep (trend_break_sweep_mortality.R:
#                   HIV burden, adjusted, 2004 or later)
#   all-cause 2004  PEPFAR's start, set in life_years_setup.R (fits within 0.004% of the best
#                   year, 2005)
#   maternal 2008   set in life_years_setup.R (maternal data start in 2000; fits within 0.08%
#                   of the best year, 2012)
# All three are read through main_break().
# One break year per outcome is used in all three columns, so each row compares the
# treatment measures at the same year. The event-study dots are the same as before.
#
# Section 2 puts the three counterfactual-deaths figures of life_years_mortality.R side by
# side (PEPFAR recipients, HIV burden, adjusted), for the slides.
#
# Run from the repository root, after trend_break_sweep_mortality.R and life_years_mortality.R:
#   Rscript analysis/parallel_trends/trend_break_fit_main_breaks.R
# Writes:
#   tables/kates_trend_breaks/figures/trend_break_fit_main_breaks_{adjusted,unadjusted}.{pdf,png}
#   tables/kates_trend_breaks/csv/trend_break_main_breaks_results.csv
#   tables/cost_effectiveness/by_outcome/figures/counterfactual_deaths_three_outcomes.{pdf,png}
#   ..._slide.{pdf,png} versions of both figures, sized for the Gates deck (slides 12 and 13)

source("analysis/parallel_trends/life_years_setup.R")  # fit_model(), main_break(), versions, add_terms(), fe_part()

outcomes <- c(mort_allcause = "All-cause mortality",
              mort_child    = "Under-5 mortality",
              mort_maternal = "Maternal mortality")
breaks <- vapply(names(outcomes), main_break, numeric(1))
specs  <- c("Unadjusted", "Adjusted")

tb_dir  <- "tables/kates_trend_breaks"
fig_dir <- file.path(tb_dir, "figures")
csv_dir <- file.path(tb_dir, "csv")
for (dd in c(fig_dir, csv_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)

# =====================================================
# 1. Trend-break fits at the main break years, with the event studies
# =====================================================

# Event study with the same X_i, sample and controls (from trend_break_mortality.R)
run_es_x <- function(d, y, fe) {
  feols(as.formula(paste0(y, " ~ i(year, x, ref = ", ref_year, ") | ", fe)),
        data = d, cluster = ~iso3c)
}

res <- list(); es <- list()
for (v in names(versions)) for (s in specs) for (y in names(outcomes)) {
  B  <- breaks[[y]]
  vv <- versions[[v]]
  m  <- fit_model(y, B, s, v)$m
  b  <- coef(m); ct <- coeftable(m); V <- vcov(m)
  w  <- c(tr_base = 1, tr_change = 1, jump = 0)[names(b)]
  res[[length(res) + 1]] <- tibble(
    version = v, spec = s, outcome = y, break_year = B,
    g1 = b[["tr_base"]],   g1_se = ct["tr_base", "Std. Error"],   g1_p = ct["tr_base", "Pr(>|t|)"],
    g2 = b[["tr_change"]], g2_se = ct["tr_change", "Std. Error"], g2_p = ct["tr_change", "Pr(>|t|)"],
    g4 = b[["jump"]],      g4_se = ct["jump", "Std. Error"],      g4_p = ct["jump", "Pr(>|t|)"],
    post_trend = sum(w * b), post_trend_se = sqrt(drop(t(w) %*% V %*% w)),
    n_obs = nobs(m), n_countries = n_countries(m, fit_model(y, B, s, v)$used))

  d   <- add_terms(vv$data, vv$xvar, B)
  ect <- coeftable(run_es_x(d, y, fe_part(s, vv$xvar)))
  keep <- grepl("^year::\\d+:x$", rownames(ect))
  es[[length(es) + 1]] <- tibble(
    version = v, spec = s, outcome = y,
    year = as.integer(sub("year::(\\d+):x", "\\1", rownames(ect)[keep])),
    est = ect[keep, "Estimate"], se = ect[keep, "Std. Error"]) |>
    bind_rows(tibble(version = v, spec = s, outcome = y, year = ref_year, est = 0, se = 0))
}
res <- bind_rows(res)
es  <- bind_rows(es) |> arrange(version, spec, outcome, year) |>
  mutate(lo = est - 1.96 * se, hi = est + 1.96 * se)
write_csv(res, file.path(csv_dir, "trend_break_main_breaks_results.csv"))

# Fitted gap vs. 2003 = γ1 (k - 2003) + 1[k >= B] (γ4 + γ2 (k - B))
fit_line <- res |>
  select(version, spec, outcome, break_year, g1, g2, g4) |>
  inner_join(distinct(es, version, spec, outcome, year),
             by = c("version", "spec", "outcome"), relationship = "one-to-many") |>
  mutate(fit  = g1 * (year - ref_year) + (year >= break_year) * (g4 + g2 * (year - break_year)),
         side = ifelse(year >= break_year, "post", "pre"))

ver_lab <- c("All PEPFAR" = "All PEPFAR", "COP" = "COP",
             "HIV burden" = "HIV prevalence 2003 (per pp)")
out_lab <- setNames(paste0(outcomes, " (break ", breaks, ")"), names(outcomes))

save_fig <- function(p, dir, name, w, h) {
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}

fit_plot <- function(s, o_lab = out_lab, v_lab = ver_lab) {
  lab <- function(d) d |> mutate(
    panel = factor(paste0(o_lab[outcome], "\n", v_lab[version]),
                   levels = as.vector(outer(v_lab, o_lab, function(a, b) paste0(b, "\n", a)))))
  e  <- lab(filter(es, spec == s))
  f  <- lab(filter(fit_line, spec == s))
  vl <- lab(distinct(f, version, outcome, break_year))
  ggplot(e, aes(year, est)) +
    geom_hline(yintercept = 0, color = ink2, linewidth = 0.4) +
    geom_vline(data = vl, aes(xintercept = break_year - 0.5), color = ink2,
               linetype = "dashed", linewidth = 0.4) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4, color = pal[1], alpha = 0.6) +
    geom_point(size = 1.2, color = pal[1]) +
    geom_line(data = f, aes(year, fit, group = side), color = pal[2], linewidth = 0.9) +
    facet_wrap(~panel, scales = "free_y", ncol = 3) +
    labs(title = paste0(s, " event studies with fitted trend breaks"),
         subtitle = paste0("Dots: event-study gap vs. 2003 (95% CI). Line: fitted trend-break model, ",
                           "breaking at each outcome's main year (dashed)."),
         caption = paste0("Country and year FE",
                          if (s == "Adjusted") " + baseline covariates x year, income group x year FE",
                          " | SEs clustered by country | HIV panels: per percentage point of 2003 prevalence"),
         x = NULL, y = "Gap vs. 2003") +
    theme_es +
    theme(plot.caption = element_text(color = ink2, hjust = 0, size = 7),
          strip.text = element_text(size = 8))
}
for (s in specs) save_fig(fit_plot(s), fig_dir, paste0("trend_break_fit_main_breaks_", tolower(s)), 9, 8.5)
# Slide version (Gates deck, slide 12): no titles, saved smaller so the text reads larger
short_out <- setNames(paste0(c("All-cause", "Under-5", "Maternal"), " (break ", breaks, ")"), names(outcomes))
short_ver <- c("All PEPFAR" = "All PEPFAR", "COP" = "COP", "HIV burden" = "HIV prevalence 2003")
save_fig(fit_plot("Adjusted", short_out, short_ver) + labs(title = NULL, subtitle = NULL, caption = NULL),
         fig_dir, "trend_break_fit_main_breaks_adjusted_slide", 5.6, 5.4)

# =====================================================
# 2. Observed vs. no-break counterfactual deaths, three outcomes side by side
# =====================================================
cf <- bind_rows(lapply(names(outcomes), function(y) {
  read_csv(file.path(ce_dir, "csv", paste0(outcome_cfg[[y]]$file, "_life_years_by_year_pepfar.csv")),
           show_col_types = FALSE) |>
    mutate(outcome = y)
})) |>
  mutate(panel = factor(out_lab[outcome], levels = out_lab))
cf_long <- bind_rows(
  transmute(cf, panel, year, deaths = deaths_obs, series = "Observed"),
  transmute(cf, panel, year, deaths = deaths_cf,  series = "Counterfactual (no break)"))

p_cf <- ggplot() +
  geom_ribbon(data = cf, aes(year, ymin = cf_lo, ymax = cf_hi), fill = pal[2], alpha = 0.18) +
  geom_line(data = cf_long, aes(year, deaths, color = series), linewidth = 0.9) +
  scale_color_manual(values = c("Observed" = pal[1], "Counterfactual (no break)" = pal[2]),
                     breaks = c("Observed", "Counterfactual (no break)"), name = NULL) +
  scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  facet_wrap(~panel, scales = "free", nrow = 1) +
  labs(x = NULL, y = "Deaths per year",
       caption = paste("PEPFAR recipients in the estimation sample (67 countries). Adjusted model, X = 2003 HIV prevalence.",
                       "Band: 95% CI. Counterfactual: no trend change or jump at the break.")) +
  theme_es +
  theme(legend.position = "top", plot.caption = element_text(color = ink2, hjust = 0, size = 7),
        strip.text = element_text(size = 9, face = "bold"))
dir.create(file.path(ce_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
save_fig(p_cf, file.path(ce_dir, "figures"), "counterfactual_deaths_three_outcomes", 11, 3.6)
# Slide version (Gates deck, slide 13): no caption, wider
save_fig(p_cf + labs(caption = NULL) +
           theme(legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
                 legend.box.spacing = unit(2, "pt")),
         file.path(ce_dir, "figures"), "counterfactual_deaths_three_outcomes_slide", 9.5, 2.6)

cat("Break years used:", paste(names(breaks), breaks, collapse = ", "), "\n")
print(res |> filter(spec == "Adjusted") |>
        select(version, outcome, break_year, g1, g2, g2_se, g2_p, post_trend, n_countries) |>
        mutate(across(where(is.double) & !break_year, ~ signif(.x, 3))))
cat("Done. Figures in", fig_dir, "and", file.path(ce_dir, "figures"), "\n")
