# install.packages("BiocManager")
# BiocManager::install("rhdf5")      # optional: hdf5r (CRAN) is used automatically if rhdf5 is missing

library(tidyverse)
library(rhdf5)

data_dir <- "C:/Users/ives435/OneDrive - PNNL/Figures_Misc/SSI_Paper_2026/hdf5"
dataset  <- "raw_data" #raw m/z
xlim_mz  <- c(500, 10000)
out_file <- "mz_facets_v2.png"
base_size <- 16

#index of files within hdf5, curated by hand
# row 1: HESI, then SSI from low to high gas settings (SSIvHESI_CA.hdf5)
# row 2: SSI 80/40 = 0 kV (from SSIvHESI_CA.hdf5), then ESSI 1-3 kV (ESSI_CA.hdf5; 0.5 kV skipped)
# ESSI_CA.hdf5 (7 spectra): idx 0 = SSI 80/40, 1 = 0.5 kV, 2 = 1 kV, 3 = 1.5 kV, 4 = 2 kV, 5 = 2.5 kV, 6 = 3 kV
# pos   = column position; idx = MetaUniDec spectrum index in that file (starts at 0)
# color = line colour for that spectrum: any hex code ("#FF0000") or R colour name ("red")
# show  = FALSE keeps the spectrum in the tibble but leaves it out of the plot
row_top <- "HESI vs SSI"
row_bot <- "SSI vs ESSI"

meta <- tribble(
  ~row,    ~pos, ~file,               ~idx, ~label,             ~color,    ~show,
  row_top, 1,    "SSIvHESI_CA.hdf5",  4,    "HESI 150 \u00b0C", "#FF0000", TRUE,
  row_top, 2,    "SSIvHESI_CA.hdf5",  0,    "SSI 25/15",        "#8000FF", TRUE,
  row_top, 3,    "SSIvHESI_CA.hdf5",  1,    "SSI 40/20",        "#00B4EC", TRUE,
  row_top, 4,    "SSIvHESI_CA.hdf5",  2,    "SSI 60/30",        "#80FFB4", TRUE,
  row_top, 5,    "SSIvHESI_CA.hdf5",  3,    "SSI 80/40",        "#FFB462", TRUE,
  row_bot, 1,    "SSIvHESI_CA.hdf5",  3,    "SSI 0 kV",         "#8000FF", TRUE,
  row_bot, 2,    "ESSI_CA.hdf5",      2,    "ESSI 1 kV",        "#1996F3", TRUE,
  row_bot, 3,    "ESSI_CA.hdf5",      3,    "ESSI 1.5 kV",      "#4DF3CE", TRUE,
  row_bot, 4,    "ESSI_CA.hdf5",      4,    "ESSI 2 kV",        "#B3F396", TRUE,
  row_bot, 5,    "ESSI_CA.hdf5",      5,    "ESSI 2.5 kV",      "#FF964F", TRUE,
  row_bot, 6,    "ESSI_CA.hdf5",      6,    "ESSI 3 kV",        "#FF0000", FALSE
) %>%
  mutate(row = fct_inorder(row))

# read one (n x 2) dataset from an .hdf5 file as a tibble(mz, intensity)
read_spectrum <- function(file, idx, ds = dataset) {
  path <- sprintf("/ms_dataset/%d/%s", idx, ds)
  if (requireNamespace("rhdf5", quietly = TRUE)) {
    m <- as.matrix(rhdf5::h5read(file, path))
  } else {
    h <- hdf5r::H5File$new(file, mode = "r")
    on.exit(h$close_all())
    m <- as.matrix(h[[path]]$read())
  }
  if (ncol(m) != 2 && nrow(m) == 2) m <- t(m)
  tibble(mz = m[, 1], intensity = m[, 2])
}

spectra <- meta %>%
  mutate(data = map2(file, idx, ~ read_spectrum(file.path(data_dir, .x), .y))) %>%
  unnest(data) %>%
  group_by(row, pos) %>%
  mutate(intensity = 100 * intensity / max(intensity)) %>%            # each spectrum to 100 %
  ungroup() %>%
  filter(show)                                                          # drop hidden spectra from plotting

mz_plot <- function(row_name) {
  ggplot(filter(spectra, row == row_name), aes(mz, intensity, colour = color)) +
    geom_line(linewidth = 0.8) +
    geom_text(data = distinct(filter(meta, show, row == row_name), row, pos, label),
              aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 1.05, vjust = 1.6,
              fontface = "bold", size = 3.6) +
    facet_grid(rows = vars(row), cols = vars(pos)) +
    scale_colour_identity() +
    scale_x_continuous(breaks = c(0, 2000, 5000, 10000),
                       labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    scale_y_continuous(breaks = c(0, 50, 100)) +
    coord_cartesian(xlim = xlim_mz, ylim = c(0, 105), expand = FALSE) +
    labs(x = "m/z (Th)", y = "Relative intensity (%)") +
    theme_classic(base_size = base_size) +
    theme(strip.background  = element_blank(),
          strip.text.x      = element_blank(),
          strip.text.y      = element_text(face = "bold"),
          panel.spacing     = unit(0.8, "lines"),
          plot.margin       = margin(5.5, 14, 5.5, 5.5))
}

p_mz_top <- mz_plot(row_top)     # HESI vs SSI
p_mz_bot <- mz_plot(row_bot)     # SSI vs ESSI
p_mz_top
p_mz_bot


## ---- charge-state bar plots (dodged bars, same colours as above) ----------------------------

library(patchwork)
charge_xlim <- c(3, 12)        # charge states to show

# Charge abundance per spectrum.
#  - UniDec's charge_data is used whenever the spectrum has it.
#  - If it is missing (e.g. the 7-spectrum ESSI_CA.hdf5) the charge distribution is ESTIMATED from the raw m/z:
#    for each z the tallest raw peak within +/- mz_tol of (M + z*1.00728)/z. This is not a UniDec result.
protein_mass <- 29090          # carbonic anhydrase, Da
mz_tol       <- 0.02           # +/- 2 % window around each expected m/z

estimate_charge <- function(raw) {
  tibble(mz = seq(charge_xlim[1], charge_xlim[2])) %>%               # 'mz' column = charge, as in charge_data
    mutate(centre    = (protein_mass + mz * 1.00728) / mz,
           intensity = map2_dbl(centre, mz, ~ {
             w <- raw$intensity[abs(raw$mz - .x) <= mz_tol * .x]
             if (length(w)) max(w) else 0 }))
}

read_charge <- possibly(~ read_spectrum(.x, .y, ds = "charge_data"), otherwise = NULL, quiet = TRUE)

charges_all <- meta %>%
  mutate(path   = file.path(data_dir, file),
         data   = map2(path, idx, read_charge),
         source = if_else(map_lgl(data, is.null), "estimated", "UniDec"),
         data   = pmap(list(data, path, idx),
                       function(d, f, i) if (is.null(d)) estimate_charge(read_spectrum(f, i, ds = "raw_data")) else d))

est <- charges_all %>% filter(show, source == "estimated") %>% pull(label)
if (length(est)) message("Charge states estimated from raw m/z (no charge_data): ", paste(est, collapse = ", "))

charges <- charges_all %>%
  select(-path) %>%
  unnest(data) %>%
  rename(charge = mz) %>%                                              # first column of charge_data is the charge
  group_by(row, pos) %>%
  mutate(intensity = 100 * intensity / max(intensity)) %>%             # most abundant charge state = 100 %
  ungroup() %>%
  filter(show, between(charge, charge_xlim[1], charge_xlim[2]))

bar_plot <- function(row_name) {
  d    <- charges %>% filter(row == row_name) %>% mutate(label = fct_reorder(label, pos))
  cols <- d %>% distinct(label, color) %>% deframe()                   # label -> colour from the tibble
  est_lab <- d %>% filter(source == "estimated") %>% pull(label) %>% unique() %>% as.character()
  ggplot(d, aes(factor(charge), intensity, fill = label)) +
    geom_col(position = position_dodge(width = 0.85), width = 0.8, color="black") +   # dodge = side by side, not stacked
    scale_fill_manual(values = cols, name = "Ionization") +
    scale_y_continuous(breaks = c(0, 50, 100)) +
    coord_cartesian(ylim = c(0, 105), expand = FALSE) +
    labs(x = "Charge", y = "Relative abundance (%)") +
    theme_classic(base_size = base_size) +
    theme(legend.position = "right",
          legend.text       = element_text(size = 8),        # label size (pt)
          legend.key.size   = unit(0.35, "cm"),              # colour swatch size
          legend.key.spacing.y = unit(1, "pt"),              # gap between entries (ggplot2 >= 3.5)
          legend.margin     = margin(0, 0, 0, 0),
          legend.box.spacing = unit(4, "pt"))   
}

p_bar_top <- bar_plot(row_top)
p_bar_bot <- bar_plot(row_bot)

p_bars <- p_bar_top / p_bar_bot
p_bars

p_final <- (p_mz_top + p_bar_top + p_mz_bot + p_bar_bot) +
  plot_layout(ncol = 2, widths = c(2.5, 1)) +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 20))
p_final

#JPR double column is 7 in wide x 9.167 in long 
ggsave("C:/Users/ives435/OneDrive - PNNL/Figures_Misc/SSI_Paper_2026/R_Figures/Figure1.png", 
       p_final, 
       units = c("in"),
       scale = 2,
       width = 7, 
       height = 5, 
       dpi = 200)



