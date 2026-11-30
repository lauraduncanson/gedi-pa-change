# Script version of figures/04_attribution.ipynb
source("fig_setup.R")
options(repr.plot.width = 12, repr.plot.height = 7, repr.plot.res = 120)
ATT <- Sys.getenv("FIG_ATTRIBUTION", "/home/jovyan/GEDI/results/attribution")
ac <- read_csv(file.path(ATT, "attribution_countries.csv"), show_col_types = FALSE) %>% filter(metric == MAIN)
as_ <- read_csv(file.path(ATT, "attribution_summary.csv"), show_col_types = FALSE) %>% filter(metric == MAIN)
KCOL <- c(undisturbed = "#6a7f99", recovering = "#5aae61", degr = "#f4a582", defor = "#b2182b")
KLAB <- c(undisturbed = "Undisturbed (invisible loss / growth)", recovering = "Recovering (disturbed 2001-2018)",
          degr = "Degradation 2019-2025", defor = "Deforestation 2019-2025")
grp_lab <- c(protected = "Protected", counterfactual = "Counterfactual")

comp <- bind_rows(as_ %>% filter(level == "continent") %>% rename(unit = continent),
                  as_ %>% filter(level == "global") %>% mutate(unit = "Global")) %>%
  filter(group %in% names(grp_lab), component %in% names(KCOL)) %>%
  mutate(group = factor(grp_lab[group], levels = grp_lab), component = factor(component, levels = names(KCOL)),
         unit = fct_relevel(factor(unit), "Global", after = Inf))
tot <- bind_rows(as_ %>% filter(level == "continent") %>% rename(unit = continent),
                 as_ %>% filter(level == "global") %>% mutate(unit = "Global")) %>%
  filter(group %in% names(grp_lab), component == "total") %>%
  mutate(group = factor(grp_lab[group], levels = grp_lab), unit = fct_relevel(factor(unit), "Global", after = Inf))
f8 <- ggplot(comp, aes(x = group, y = contribution, fill = component)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_col(width = 0.7) +
  geom_point(data = tot, aes(x = group, y = contribution), inherit.aes = FALSE, shape = 23, size = 2.8, fill = "white") +
  facet_wrap(~ unit, nrow = 1) +
  scale_fill_manual(values = KCOL, labels = KLAB, name = NULL) +
  labs(x = NULL, y = "Contribution to mean AGBD change, T1 to T2 (Mg/ha)",
       title = "Sources of biomass change in protected areas and their counterfactuals",
       caption = "Diamonds: total change (sum of components). Drift-corrected AGBD.") +
  theme_fig() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
f8
save_fig(f8, "fig8_change_components", 13, 6.5)

did_c <- ac %>% filter(group == "DiD", component %in% c("composition", "within", "total"))
top <- did_c %>% filter(component == "total") %>% slice_max(abs(contribution_Tg), n = 15) %>% pull(iso3)
d9 <- did_c %>% filter(iso3 %in% top, component != "total") %>%
  mutate(component = recode(component, composition = "Less disturbed area", within = "Less change within forest type"))
t9 <- did_c %>% filter(iso3 %in% top, component == "total")
f9a <- ggplot(d9, aes(y = fct_reorder(iso3, contribution_Tg, .fun = sum), x = contribution_Tg, fill = component)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_col(width = 0.7) +
  geom_point(data = t9, aes(y = iso3, x = contribution_Tg), inherit.aes = FALSE, shape = 23, size = 2.4, fill = "white") +
  scale_fill_manual(values = c(`Less disturbed area` = "#b2182b", `Less change within forest type` = "#6a7f99"), name = NULL) +
  labs(x = "Avoided loss (Tg AGB)", y = NULL, title = "a  Countries") + theme_fig() + theme(legend.position = "bottom")
gl <- as_ %>% filter(level == "global", group == "DiD", grepl("^(composition|within)_", component)) %>%
  separate(component, c("part", "k"), sep = "_", extra = "merge") %>%
  mutate(part = recode(part, composition = "Less disturbed area", within = "Less change within forest type"),
         k = factor(k, levels = names(KCOL)))
f9b <- ggplot(gl, aes(x = part, y = contribution_Tg, fill = k)) +
  geom_hline(yintercept = 0, colour = "grey40") + geom_col(width = 0.6) +
  scale_fill_manual(values = KCOL, labels = KLAB, name = NULL) +
  labs(x = NULL, y = "Avoided loss (Tg AGB)", title = "b  Global, by forest stratum") +
  theme_fig() + theme(legend.position = "bottom", legend.direction = "vertical")
f9 <- f9a + f9b + plot_layout(widths = c(1.4, 1))
f9
save_fig(f9, "fig9_did_attribution", 13, 7)
as_ %>% filter(level == "global", group == "DiD", component %in% c("composition", "within", "total")) %>%
  select(component, contribution, contribution_Tg, Tg_lo, Tg_hi) %>% print()