# Cost-benefit of PEPFAR from the growth effect alone
# Author: Anthony Babu
#
# Values the panel growth estimates (Tables 3-4) in dollars and compares them with PEPFAR
# spending. For each PEPFAR country, the counterfactual "no-PEPFAR" GDP per capita removes
# the estimated effect beta (percentage points of growth per year) from every year from 2004:
#   GDPpc_cf_t = GDPpc_t / (1 + beta/100)^(years since 2003)
#   gain_t     = (GDPpc_t - GDPpc_cf_t) x population_t
# Gains and PEPFAR disbursements (both constant 2022 US$) are discounted at 3% to 2004 and
# summed over 2004-2022.
#
# Scenarios for beta: 1.1 (unadjusted, without Equatorial Guinea), 1.3 (winsorized) and
# 1.6 (unadjusted, raw). "Persistent": the effect accumulates every year to 2022. "Fading":
# the effect stops accumulating after 2013, as in KFF's finding that the growth gap is
# concentrated in 2004-13; the level gain reached by 2013 is kept.
#
# Aggregation matters. The All PEPFAR group includes very large economies (China, India,
# Brazil, Russia, Mexico, Indonesia) where PEPFAR was a tiny share of the economy; the
# panel coefficient is an unweighted average across countries, so applying it to their GDP
# would let them dominate. We therefore report (a) the sum over all 90 countries, (b) the
# sum excluding those six, (c) the high-HIV PEPFAR countries (2003 prevalence of 5% or
# more), where PEPFAR was concentrated and large relative to GDP, and (d) the median of country-level benefit-cost ratios, and the
# break-even beta: the growth effect at which discounted GDP gains equal PEPFAR spending.
# Spending is PEPFAR money booked to each country; only about half of PEPFAR's HIV budget
# is attributed to a study country, so ratios are also shown with spending doubled.
#
# Run from the repository root:  Rscript analysis/counterfactual_epi/growth_cost_benefit.R
# Writes to tables/cost_benefit_growth/

source("analysis/econ_setup.R")

out_dir <- "tables/cost_benefit_growth"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

r      <- 0.03
betas  <- c(1.1, 1.3, 1.6)
giants <- c("CHN", "IND", "BRA", "RUS", "MEX", "IDN")
# High-HIV PEPFAR countries (2003 adult prevalence of 5% or more): where PEPFAR money and
# the epidemic were concentrated, and PEPFAR was large relative to the economy
high_hiv <- panel |> filter(year == 2003, grp_pepfar_any == 1, bl_hiv_prev >= 5) |> pull(iso3c)

d <- panel |>
  filter(grp_pepfar_any == 1, year >= 2004, year <= 2022) |>
  mutate(n = year - 2003, disc = 1 / (1 + r)^(year - 2004),
         pepfar = coalesce(pepfar, 0))

gains <- function(beta, fade) {
  d |>
    mutate(k = if (fade) pmin(n, 10) else n,
           gain = (gdp_pc - gdp_pc / (1 + beta / 100)^k) * pop_total) |>
    group_by(iso3c) |>
    summarise(pv_gain = sum(gain * disc, na.rm = TRUE),
              pv_cost = sum(pepfar * disc, na.rm = TRUE), .groups = "drop")
}

res <- list()
for (fade in c(FALSE, TRUE)) for (b in betas) {
  g <- gains(b, fade)
  for (agg in c("all", "no_giants", "high_hiv")) {
    gg <- switch(agg, all = g, no_giants = filter(g, !iso3c %in% giants),
                 high_hiv = filter(g, iso3c %in% high_hiv))
    res[[length(res) + 1]] <- tibble(
      scenario = if (fade) "Fading after 2013" else "Persistent", beta = b, countries = agg,
      n_countries = nrow(gg), pv_gain_bn = sum(gg$pv_gain) / 1e9, pv_cost_bn = sum(gg$pv_cost) / 1e9,
      ratio = sum(gg$pv_gain) / sum(gg$pv_cost),
      ratio_double_cost = sum(gg$pv_gain) / (2 * sum(gg$pv_cost)),
      median_country_ratio = median(gg$pv_gain[gg$pv_cost > 0] / gg$pv_cost[gg$pv_cost > 0]))
  }
}
res <- bind_rows(res)
write_csv(res, file.path(out_dir, "growth_cost_benefit.csv"))

# Break-even beta: smallest growth effect whose discounted GDP gain equals PEPFAR spending
breakeven <- function(fade, keep) {
  f <- function(b) { g <- filter(gains(b, fade), iso3c %in% keep); sum(g$pv_gain) - sum(g$pv_cost) }
  uniroot(f, c(1e-6, 5))$root
}
all_c <- unique(d$iso3c)
be <- tibble(
  countries  = c("all", "no_giants", "high_hiv"),
  persistent = c(breakeven(FALSE, all_c), breakeven(FALSE, setdiff(all_c, giants)), breakeven(FALSE, high_hiv)),
  fading     = c(breakeven(TRUE, all_c),  breakeven(TRUE, setdiff(all_c, giants)),  breakeven(TRUE, high_hiv)))
write_csv(be, file.path(out_dir, "growth_breakeven.csv"))

print(res, width = 200); print(be)
cat("Growth cost-benefit done. Output in", out_dir, "\n")
