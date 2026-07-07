#===============================================================================
# MEAN LEVERAGE PER SITE × SOLUTE (NO RAW VALUES)
#===============================================================================

#For leverage, we are using concentration mg/L NOT mass which accounts for discharge. Right?
#As of July 7, 2026 this is using data from May 2024 to October 2025, two years of data snowmelt to snowfall.

library(tidyverse)
library(lubridate)
library(viridis)

#===============================================================================
# READ DATA
#===============================================================================

combined_data <- read.csv(
  "02_data/combined_data.csv",
  stringsAsFactors = FALSE
)

#===============================================================================
# PREP DATA
#===============================================================================

usf_data <- combined_data %>%
  mutate(date = ymd(date)) %>%
  filter(!is.na(q), campaign > 6) %>%
  group_by(site) %>%
  filter(n() > 2) %>%
  ungroup() %>%
  select(
    site,
    date,
    q,
    area_m2,
    location,
    independence_status,
    network_role,
    campaign,
    mean_annual_ppt_mm, 
    mean_elevation_m,
    npoc_conc,
    tdn_conc,
    nh4_conc,
    po4_conc,
    cl_conc,
    no3_conc,
    so4_conc,
    na_conc,
    k_conc,
    mg_conc,
    ca_conc,
    tss_conc,
    afdm_conc
  )

#===============================================================================
# LONG FORMAT
#===============================================================================

chem_long <- usf_data %>%
  pivot_longer(
    cols = c(
      npoc_conc,
      tdn_conc,
      nh4_conc,
      po4_conc,
      cl_conc,
      no3_conc,
      so4_conc,
      na_conc,
      k_conc,
      mg_conc,
      ca_conc,
      tss_conc,
      afdm_conc),
    names_to = "analyte",
    values_to = "concentration")

#===============================================================================
# OUTLET VALUES
#===============================================================================

outlet_data <- chem_long %>%
  
  filter(network_role == "Outlet") %>%
  
  group_by(campaign, analyte) %>%
  
  summarise(
    c_out = mean(concentration, na.rm = TRUE),     
    q_out = mean(q, na.rm = TRUE),
    area_out = mean(area_m2, na.rm = TRUE),
    .groups = "drop"
  )

#===============================================================================
# LEVERAGE CALCULATION
#===============================================================================

chem_long <- chem_long %>%
  
  left_join(outlet_data, by = c("campaign", "analyte")) %>%
  
  mutate(
    Subcatchment_Leverage =
      ((concentration - c_out) *
      (area_m2 / area_out) *
      (q / q_out)/c_out),
    
    leverage_percent = 100 * Subcatchment_Leverage
  )

#===============================================================================
# FILTER VALID DATA ONLY
#===============================================================================

leverage_data <- chem_long %>%
  
  filter(
    network_role != "Outlet",
    is.finite(leverage_percent)) 



#===============================================================================
# CLEAN LABELS
#===============================================================================

leverage_data <- leverage_data %>%
  
  mutate(
    analyte_label = case_when(
      analyte == "npoc_conc" ~ "DOC",
      analyte == "no3_conc"  ~ "NO3",
      analyte == "nh4_conc"  ~ "NH4",
      analyte == "tdn_conc"  ~ "TDN",
      analyte == "po4_conc"  ~ "PO4",
      analyte == "cl_conc"   ~ "Cl",
      analyte == "so4_conc"  ~ "SO4",
      analyte == "na_conc"   ~ "Na",
      analyte == "k_conc"    ~ "K",
      analyte == "ca_conc"   ~ "Ca",
      analyte == "tss_conc"  ~ "TSS",
      analyte == "afdm_conc" ~ "AFDM",
      TRUE ~ analyte
    )
  )

#===============================================================================
# COLLAPSE TO SITE MEANS
#===============================================================================

site_leverage <- leverage_data %>%
  
  group_by(location, site, analyte_label) %>%
  
  summarise(
    
    mean_leverage = mean(leverage_percent, na.rm = TRUE),
    se_leverage   = sd(leverage_percent, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

#===============================================================================
# PLOT (ONE POINT PER SITE)
#===============================================================================

p_site_means <- ggplot(
  site_leverage,
  
  aes(
    x = analyte_label,
    y = mean_leverage,
    color = analyte_label
  )
) +
  
  geom_point(size = 4) +
  
  geom_errorbar(
    aes(
      ymin = mean_leverage - se_leverage,
      ymax = mean_leverage + se_leverage
    ),
    width = 0.2
  ) +
  
  facet_wrap(~ location, nrow = 1) +
  
  scale_color_viridis_d() +
  
  theme_bw(base_size = 14) +
  
  labs(
    title = "Mean Subcatchment Leverage per Site",
    x = NULL,
    y = "Mean Leverage (%)"
  ) +
  
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

#===============================================================================
# VIEW + SAVE
#===============================================================================

print(p_site_means)

ggsave(
  "04_figures/site_mean_leverage_only.png",
  p_site_means,
  width = 9,
  height = 5,
  dpi = 300
)


#===============================================================================
# FILTER EXTREMES FIRST
#===============================================================================

leverage_data <- leverage_data %>%
  filter(is.finite(leverage_percent),
         abs(leverage_percent) <= 20)


#===============================================================================
# Analytes of interest for watershed + SET ORDER
#===============================================================================

site_leverage_plot <- site_leverage %>%
  
  filter(analyte_label %in% c("DOC", "NO3", "Cl", "TDN", "TSS")) %>%
  
  mutate(
    analyte_label = factor(
      analyte_label,
      levels = c("DOC", "NO3", "Cl", "TDN", "TSS")
    )
  )

#===============================================================================
# BOX PLOT
#===============================================================================

p_site_box <- ggplot(
  site_leverage_plot,
  
  aes(
    x = analyte_label,
    y = mean_leverage,
    fill = analyte_label
  )
) +
  
  geom_boxplot(
    alpha = 0.85,
    outlier.shape = NA
  ) +
  
  geom_jitter(
    width = 0.15,
    alpha = 0.6,
    size = 1.6
  ) +
  
  facet_wrap(
    ~ location,
    nrow = 1,
    labeller = labeller(
      location = c(
        lower = "Lower",
        middle = "Middle",
        upper = "Upper"
      )
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      DOC = "DOC",
      NO3 = expression(NO[3]),
      Cl  = "Cl",
      TDN = "TDN",
      TSS = "TSS"
    )
  ) +
  
  scale_fill_viridis_d() +
  
  theme_bw(base_size = 14) +
  
  labs(
    title = "Subcatchment Leverage",
    x = NULL,
    y = "Mean Leverage (%)"
  ) +
  
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

print(p_site_box)
#===============================================================================
# VIEW + SAVE
#===============================================================================

print(p_site_box)

ggsave(
  "04_figures/site_mean_leverage_boxplot_less.png",
  p_site_box,
  width = 9,
  height = 5,
  dpi = 300
)

#===============================================================================
# SAVE
#===============================================================================

ggsave(
  "04_figures/leverage_three_panel_framework.png",
  combined_leverage_plot,
  width = 18,
  height = 6,
  dpi = 300
)

