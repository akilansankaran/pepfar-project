# Counterfactual for growth: cost-effectiveness and benefit/cost of PEPFAR's growth effect
# Author: Anthony Babu
#
# The growth counterpart of the mortality cost-effectiveness tables
# (analysis/parallel_trends/cost_benefit_income_groups.R). Values the panel estimate of
# PEPFAR's effect on GDP per capita growth (Table 3) in dollars and compares it with PEPFAR
# spending.
#
# Counterfactual. For each PEPFAR country, "no-PEPFAR" GDP per capita removes the estimated
# effect beta (percentage points of growth a year) from every year from 2004:
#   GDPpc_cf_t = GDPpc_t / (1 + beta/100)^(t - 2003)
#   GDP gain_t = (GDPpc_t - GDPpc_cf_t) x population_t
# Gains and PEPFAR disbursements (constant 2022 US$, as booked to each country) are discounted
# at 3% to 2004 and summed over 2004-2022.
#
# Main scenario: beta = 1.61 (All PEPFAR, unadjusted, raw outcome), 95% CI from its clustered
# standard error (0.726), effect persisting to 2022. The six largest PEPFAR economies (China,
# India, Brazil, Russia, Mexico, Indonesia) are excluded: the coefficient is an unweighted
# average across countries, and applied to their GDP, where PEPFAR was a negligible share of the
# economy, it would dominate every total. They are included in Panel B.
#
# Panel A, by World Bank income group in 2003 (before PEPFAR; high income grouped with
#   upper-middle): PEPFAR $, GDP gain with 95% CI, GDP gain per person in 2022, break-even
#   growth effect (the beta at which discounted GDP gains equal PEPFAR spending), and
#   benefit/cost (GDP gain / PEPFAR $). The same beta is applied to every group; the panel
#   regressions do not estimate group-specific effects.
# Panel B, alternative assumptions: other estimates of beta, an effect that stops accumulating
#   after 2013 (KFF finds the growth gap concentrated in 2004-13), 0% and 5% discounting,
#   doubled PEPFAR cost (only about half of PEPFAR's HIV budget is booked to a country), all 90
#   recipients, the 15 high-HIV recipients (2003 prevalence >= 5%), and COP countries.
# Figure: each country's break-even growth effect against the estimated effect.
#
# Run from the repository root:  Rscript analysis/counterfactual_epi/growth_cost_benefit.R
# Writes to tables/cost_benefit_growth/

source("analysis/econ_setup.R")

out_dir <- "tables/cost_benefit_growth"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

beta_main <- 1.609; beta_se <- 0.726          # Table 3, column (1), raw outcome
r_main    <- 0.03
giants    <- c("CHN", "IND", "BRA", "RUS", "MEX", "IDN")
grp_lab   <- c(L = "Low income", LM = "Lower-middle income", UM = "Upper-middle income (and high)")

base <- panel |>
  filter(grp_pepfar_any == 1, year >= 2004, year <= 2022) |>
  mutate(n = year - 2003, pepfar = coalesce(pepfar, 0),
         grp = recode(bl_wb_income, H = "UM"))
countrycode_names <- c(ZAF = "South Africa", KEN = "Kenya", UGA = "Uganda", NGA = "Nigeria", TZA = "Tanzania",
  MOZ = "Mozambique", ZMB = "Zambia", ETH = "Ethiopia", MWI = "Malawi", COD = "DR Congo", ZWE = "Zimbabwe",
  CIV = "Cote d'Ivoire", HTI = "Haiti", BWA = "Botswana", NAM = "Namibia", RWA = "Rwanda", LSO = "Lesotho",
  SWZ = "Eswatini", CMR = "Cameroon", VNM = "Vietnam", GHA = "Ghana", BDI = "Burundi", KHM = "Cambodia",
  GUY = "Guyana", DOM = "Dominican Rep.", UKR = "Ukraine", AGO = "Angola", MLI = "Mali", SEN = "Senegal",
  ERI = "Eritrea", LBR = "Liberia", JAM = "Jamaica", SLE = "Sierra Leone")
high_hiv <- panel |> filter(year == 2003, grp_pepfar_any == 1, bl_hiv_prev >= 5) |> pull(iso3c)
cop      <- panel |> filter(year == 2003, grp_pepfar_cop == 1) |> pull(iso3c)
main_set <- setdiff(unique(base$iso3c), giants)

# Discounted totals for a set of countries
totals <- function(countries, beta, r = r_main, fade = FALSE, cost_mult = 1) {
  d <- base |>
    filter(iso3c %in% countries) |>
    mutate(k = if (fade) pmin(n, 10) else n,
           disc = 1 / (1 + r)^(year - 2004),
           gain = (gdp_pc - gdp_pc / (1 + beta / 100)^k) * pop_total)
  g2022 <- filter(d, year == 2022)
  tibble(n_countries = n_distinct(d$iso3c),
         pepfar_bn   = cost_mult * sum(d$pepfar * d$disc, na.rm = TRUE) / 1e9,
         gain_bn     = sum(d$gain * d$disc, na.rm = TRUE) / 1e9,
         gain_pc_2022 = sum(g2022$gain, na.rm = TRUE) / sum(g2022$pop_total[!is.na(g2022$gain)]))
}
breakeven <- function(countries, r = r_main, fade = FALSE, cost_mult = 1) {
  f <- function(b) { t <- totals(countries, b, r, fade, cost_mult); t$gain_bn - t$pepfar_bn }
  if (f(1e-8) >= 0) return(0)
  uniroot(f, c(1e-8, 10), tol = 1e-10)$root
}
lo <- beta_main - 1.96 * beta_se; hi <- beta_main + 1.96 * beta_se

# ---- Panel A: by income group ----
groups_A <- c(lapply(names(grp_lab), \(g) unique(base$iso3c[base$grp == g & base$iso3c %in% main_set])),
              list(main_set))
names(groups_A) <- c(grp_lab, "All recipients (excl. six largest)")
A <- bind_rows(lapply(names(groups_A), \(nm) {
  cs <- groups_A[[nm]]
  t  <- totals(cs, beta_main)
  tibble(panel = "A", row = nm, t,
         gain_lo_bn = totals(cs, lo)$gain_bn, gain_hi_bn = totals(cs, hi)$gain_bn,
         breakeven_pp = breakeven(cs), benefit_cost = t$gain_bn / t$pepfar_bn)
}))

# ---- Panel B: alternative assumptions (all recipients excl. the six largest unless stated) ----
alt <- list(
  list("Main: $\\beta = 1.61$ (unadjusted), persistent, 3\\%",            main_set, 1.609, 0.03, FALSE, 1),
  list("$\\beta = 1.12$ (without Equatorial Guinea)",                     main_set, 1.115, 0.03, FALSE, 1),
  list("$\\beta = 1.31$ (winsorized)",                                    main_set, 1.305, 0.03, FALSE, 1),
  list("$\\beta = 3.28$ (adjusted)",                                      main_set, 3.282, 0.03, FALSE, 1),
  list("Effect stops accumulating after 2013",                      main_set, 1.609, 0.03, TRUE,  1),
  list("0\\% discount rate",                                        main_set, 1.609, 0.00, FALSE, 1),
  list("5\\% discount rate",                                        main_set, 1.609, 0.05, FALSE, 1),
  list("PEPFAR cost doubled (unattributed spending)",               main_set, 1.609, 0.03, FALSE, 2),
  list("15 high-HIV recipients (prevalence $\\geq$ 5\\%)",          high_hiv, 1.609, 0.03, FALSE, 1),
  list("COP countries, $\\beta = 2.06$ (COP estimate)",                   setdiff(cop, giants), 2.063, 0.03, FALSE, 1),
  list("All 90 recipients, incl.\\ six largest",                    unique(base$iso3c), 1.609, 0.03, FALSE, 1))
B <- bind_rows(lapply(alt, \(a) {
  t <- totals(a[[2]], a[[3]], a[[4]], a[[5]], a[[6]])
  tibble(panel = "B", row = a[[1]], t, breakeven_pp = breakeven(a[[2]], a[[4]], a[[5]], a[[6]]),
         benefit_cost = t$gain_bn / t$pepfar_bn)
}))
res <- bind_rows(A, B)
write_csv(res, file.path(out_dir, "growth_cost_benefit.csv"))

# ---- LaTeX ----
bn  <- function(v) ifelse(v >= 100, formatC(v, format = "f", digits = 0, big.mark = ","),
                          formatC(v, format = "f", digits = 1, big.mark = ","))
usd <- function(v) paste0("\\$", formatC(v, format = "f", digits = 0, big.mark = ","))
rows <- list("\\multicolumn{8}{l}{\\textit{A. By income group, main scenario}} \\\\")
for (i in which(res$panel == "A")) { q <- res[i, ]
  rows[[length(rows) + 1]] <- c(q$row, q$n_countries, bn(q$pepfar_bn), bn(q$gain_bn),
                                sprintf("[%s, %s]", bn(q$gain_lo_bn), bn(q$gain_hi_bn)),
                                usd(q$gain_pc_2022), sprintf("%.3f", q$breakeven_pp),
                                formatC(q$benefit_cost, format = "f", digits = 0, big.mark = ","))
}
rows <- c(rows, "\\midrule", "\\multicolumn{8}{l}{\\textit{B. Alternative assumptions}} \\\\")
for (i in which(res$panel == "B")) { q <- res[i, ]
  rows[[length(rows) + 1]] <- c(q$row, q$n_countries, bn(q$pepfar_bn), bn(q$gain_bn), "",
                                usd(q$gain_pc_2022), sprintf("%.3f", q$breakeven_pp),
                                formatC(q$benefit_cost, format = "f", digits = 0, big.mark = ","))
}
write_tex_table(
  file    = file.path(out_dir, "growth_cost_benefit.tex"),
  caption = "Growth: cost-effectiveness and benefit/cost of PEPFAR by World Bank income group",
  label   = "tab:growth_cost_benefit",
  head    = list(c("", "", "PEPFAR \\$", "GDP gain", "", "Gain per", "Break-even", "Benefit/"),
                 c("", "Countries", "(bn)", "(bn)", "95\\% CI", "person, 2022", "effect (pp)", "cost")),
  rows    = rows,
  notes   = paste(
    "Counterfactual GDP per capita removes the estimated PEPFAR effect on GDP per capita growth",
    "($\\beta$ percentage points a year, Table~\\ref{tab:crown_twfe_robust_gdp_pc_growth}) from every",
    "year from 2004: $\\mathrm{GDPpc}^{cf}_t = \\mathrm{GDPpc}_t/(1+\\beta/100)^{t-2003}$; the GDP gain",
    "is the difference times population. Main scenario: $\\beta = 1.61$ (All PEPFAR, unadjusted),",
    "with the 95\\% CI from its clustered standard error, effect persisting to 2022. GDP gains and",
    "PEPFAR disbursements booked to each country, in constant 2022 US\\$, are discounted at 3\\% to",
    "2004 and summed over 2004--2022. Gain per person: GDP per capita gain in 2022 (undiscounted).",
    "Break-even effect: the growth effect at which discounted GDP gains equal PEPFAR spending.",
    "Benefit/cost: GDP gain / PEPFAR \\$. Income group as of 2003 (World Bank historical",
    "classification), high income grouped with upper-middle; the same $\\beta$ is applied to every",
    "group. The six largest PEPFAR economies (China, India, Brazil, Russia, Mexico, Indonesia) are",
    "excluded except in the last row of Panel B, because the coefficient is an unweighted average",
    "across countries and PEPFAR was a negligible share of their economies. Only about half of",
    "PEPFAR's HIV budget is booked to a study country; the doubled-cost row allows for the rest.",
    "These figures value an association as if it were causal: parallel trends fail for growth and",
    "the effect is not larger where HIV prevalence was higher (Section~\\ref{sec:growth_robustness})."),
  align = "lrrrcrrr", resize = TRUE)

# ---- Figure: break-even growth effect by country ----
by_country <- bind_rows(lapply(main_set, \(c) {
  t <- totals(c, beta_main)
  if (t$pepfar_bn <= 0 || is.na(t$gain_bn)) return(NULL)
  tibble(iso3c = c, grp = base$grp[base$iso3c == c][1], pepfar_bn = t$pepfar_bn,
         breakeven_pp = breakeven(c), high_hiv = c %in% high_hiv)
})) |> arrange(breakeven_pp)
write_csv(by_country, file.path(out_dir, "growth_breakeven_by_country.csv"))
fig <- ggplot(by_country, aes(breakeven_pp, reorder(iso3c, breakeven_pp), colour = high_hiv)) +
  geom_vline(xintercept = beta_main, linetype = "dashed", colour = pal[2]) +
  geom_vline(xintercept = lo, linetype = "dotted", colour = pal[2]) +
  geom_point(size = 1.6) +
  scale_x_log10(breaks = c(0.0001, 0.001, 0.01, 0.1, 1),
                labels = c("0.0001", "0.001", "0.01", "0.1", "1")) +
  scale_colour_manual(values = c(`TRUE` = pal[1], `FALSE` = "grey55"),
                      labels = c(`TRUE` = "HIV prevalence 2003 >= 5%", `FALSE` = "Other recipients"), name = NULL) +
  annotate("text", x = beta_main, y = 3, label = "estimated effect 1.61 pp", hjust = 1.05,
           size = 3, colour = pal[2]) +
  labs(x = "Growth effect needed for GDP gains to equal PEPFAR spending (pp a year, log scale)",
       y = NULL, title = "Break-even growth effect by PEPFAR recipient",
       subtitle = "Dashed: estimated effect (1.61 pp); dotted: lower end of its 95% CI (0.19 pp)") +
  theme_minimal(base_size = 9) +
  theme(axis.text.y = element_text(size = 5), legend.position = "bottom", panel.grid.minor = element_blank())
for (ext in c("pdf", "png"))
  ggsave(file.path(out_dir, paste0("growth_breakeven_by_country.", ext)), fig, width = 6.5, height = 9, dpi = 200)
# Slide version: the 20 recipients with the most PEPFAR spending, labelled by name
top20 <- by_country |> slice_max(pepfar_bn, n = 20) |>
  mutate(name = countrycode_names[iso3c], name = ifelse(is.na(name), iso3c, name))
fig20 <- ggplot(top20, aes(breakeven_pp, reorder(name, breakeven_pp))) +
  geom_vline(xintercept = beta_main, linetype = "dashed", colour = pal[2], linewidth = 0.8) +
  geom_vline(xintercept = lo, linetype = "dotted", colour = pal[2], linewidth = 0.8) +
  geom_segment(aes(x = 0.001, xend = breakeven_pp, yend = reorder(name, breakeven_pp)), colour = "grey80") +
  geom_point(size = 3, colour = pal[1]) +
  scale_x_log10(limits = c(0.001, 3), breaks = c(0.001, 0.01, 0.1, 1), labels = c("0.001", "0.01", "0.1", "1")) +
  annotate("text", x = beta_main, y = 1.2, label = "estimate\n1.61 pp", hjust = -0.08, size = 4, colour = pal[2]) +
  annotate("text", x = lo, y = 1.2, label = "95% CI\nlow 0.19", hjust = 1.08, size = 4, colour = pal[2]) +
  labs(x = "Growth effect needed to break even (pp a year, log scale)", y = NULL) +
  theme_minimal(base_size = 15) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
ggsave(file.path(out_dir, "growth_breakeven_top20.png"), fig20, width = 9, height = 5.4, dpi = 220)

writeLines(c("\\begin{figure}[p]", "\\centering",
             "\\includegraphics[height=0.85\\textheight]{cost_benefit_growth/growth_breakeven_by_country.pdf}",
             "\\caption{Break-even growth effect by PEPFAR recipient: the growth effect at which discounted GDP gains, 2004--2022, equal PEPFAR spending in that country. Dashed line: estimated effect; dotted: lower end of its 95\\% confidence interval.}",
             "\\label{fig:growth_breakeven}", "\\end{figure}"),
           file.path(out_dir, "growth_breakeven_figure.tex"))

print(res, width = 200)
cat("Countries with break-even above the CI lower end (0.19 pp):",
    paste(by_country$iso3c[by_country$breakeven_pp > lo], collapse = ", "), "\n")
cat("Growth cost-benefit done. Output in", out_dir, "\n")
