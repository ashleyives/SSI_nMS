# install.packages("BiocManager")
# BiocManager::install("rhdf5")      # optional: hdf5r (CRAN) is used automatically if rhdf5 is missing

library(tidyverse)
library(patchwork)

data_dir  <- "C:/Users/ives435/OneDrive - PNNL/Figures_Misc/SSI_Paper_2026/hdf5"
base_size <- 16
leg_title <- "Ionization"      # shared legend title (used by every colour scale so patchwork merges the legends)

xlim_mz   <- c(500, 20000)     # top row: raw m/z
xlim_mass <- c(0, 125)         # second row: deconvolved mass, kDa
mass_win  <- 400               # Da: +/- window around each species mass used to read its abundance

# ---- conditions (one per spectrum) ---------------------------------------------------------------
# pos   = left-to-right order in every plot; the row order below also sets the legend order
# idx   = MetaUniDec spectrum index in the file (starts at 0): 0 = HESI -125 eV, 1 = HESI -50 eV, 2 = SSI
# color = line / bar colour: any hex code ("#FF0000") or R colour name ("red")
# show  = FALSE keeps the spectrum in the tibble but leaves it out of every plot
meta <- tribble(
  ~pos, ~file,       ~idx, ~label,             ~color,    ~show,
  1,    "ConA.hdf5", 1,    "HESI -50 eV",      "#FFB462", TRUE,
  2,    "ConA.hdf5", 0,    "HESI -125 eV",     "#1996F3", TRUE,
  3,    "ConA.hdf5", 2,    "SSI",              "#8000FF", TRUE
) %>%
  mutate(label = fct_inorder(label))

# ---- species: the four peaks picked in MetaUniDec (masses in Da) ---------------------------------
# 25,690 / 51,400 / 77,090 / 102,770 Da = 1x / 2x / 3x / 4x the monomer.
# Add or remove rows here and every plot updates.
species <- tribble(
  ~species,    ~mass,
  "Monomer",   25690,
  "Dimer",     51400,
  "Trimer",    77090,
  "Tetramer",  102770
) %>%
  mutate(species = fct_inorder(species))

# ---- species to ignore in a given condition (e.g. a deconvolution artefact) ---------------------------------
# these species are set to 0 in the abundance bars and get no label on the mass plot; the data stay in the file
exclude <- tribble(
  ~label, ~species,
  "SSI",  "Dimer"
)
hide_in_trace <- FALSE         # TRUE also blanks the excluded peak in the deconvolved-mass line (b), +/- trace_win Da
trace_win     <- 1000

# ---- reader ---------------------------------------------------------------------------------------
# read one (n x 2) dataset from an .hdf5 file as a tibble(x, y); NULL-safe use via possibly() below
read_spectrum <- function(file, idx, ds = "raw_data") {
  path <- sprintf("/ms_dataset/%d/%s", idx, ds)
  if (requireNamespace("rhdf5", quietly = TRUE)) {
    m <- as.matrix(rhdf5::h5read(file, path))
  } else {
    h <- hdf5r::H5File$new(file, mode = "r")
    on.exit(h$close_all())
    m <- as.matrix(h[[path]]$read())
  }
  if (ncol(m) != 2 && nrow(m) == 2) m <- t(m)
  tibble(x = m[, 1], y = m[, 2])
}

load_ds <- function(ds) {
  meta %>%
    mutate(data = map2(file, idx, ~ read_spectrum(file.path(data_dir, .x), .y, ds))) %>%
    unnest(data) %>%
    group_by(pos) %>%
    mutate(y = 100 * y / max(y)) %>%                    # each spectrum to 100 %
    ungroup() %>%
    filter(show)
}

cols <- meta %>% filter(show) %>% select(label, color) %>% deframe()

# shared look for the two facet rows (one facet per condition, no strips)
facet_theme <- theme_classic(base_size = base_size) +
  theme(strip.background = element_blank(),
        strip.text.x     = element_text(face = "bold", size = base_size, hjust = 0.5),   # condition title centred over each facet
        panel.spacing    = unit(0.8, "lines"),
        plot.margin      = margin(5.5, 14, 5.5, 5.5))

## ---- row 1: raw m/z ------------------------------------------------------------------------------
mz <- load_ds("raw_data") %>% rename(mz = x)

p_mz <- ggplot(mz, aes(mz, y, colour = label)) +
  geom_line(linewidth = 0.8, key_glyph = "rect") +
  facet_grid(cols = vars(label)) +
  scale_colour_manual(values = cols, name = leg_title) +
  scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  scale_y_continuous(breaks = c(0, 50, 100)) +
  coord_cartesian(xlim = xlim_mz, ylim = c(0, 105), expand = FALSE) +
  labs(x = "m/z (Th)", y = "Relative intensity (%)") +
  facet_theme
p_mz

## ---- row 2: deconvolved mass (UniDec mass_data) ----------------------------------------------------
mass <- load_ds("mass_data") %>% mutate(mass_kda = x / 1000)
if (hide_in_trace) {
  ex_masses <- exclude %>% left_join(mutate(species, species = as.character(species)), by = "species")
  for (i in seq_len(nrow(ex_masses)))
    mass <- mass %>% mutate(y = if_else(as.character(label) == ex_masses$label[i] & abs(x - ex_masses$mass[i]) <= trace_win, NA_real_, y))
}

# abundance of each species = tallest point of mass_data within +/- mass_win Da of the picked mass
# (the same "peak height" MetaUniDec uses for its extracts)
species_amt <- meta %>%
  filter(show) %>%
  mutate(data = map2(file, idx, ~ read_spectrum(file.path(data_dir, .x), .y, "mass_data"))) %>%
  crossing(species) %>%                                                    # every condition x every species
  mutate(height = map2_dbl(data, mass, ~ max(.x$y[abs(.x$x - .y) <= mass_win]))) %>%
  select(-data) %>%
  mutate(excluded = paste(label, species) %in% paste(exclude$label, exclude$species),
         height   = if_else(excluded, 0, height)) %>%                    # excluded species count as absent
  group_by(pos) %>%
  mutate(percent  = 100 * height / sum(height),                            # % of all species
         rel_max  = 100 * height / max(height)) %>%                        # % of the tallest species (as in MetaUniDec extracts)
  ungroup()

# species labels on the mass plot (only where the species is clearly present)
mass_labels <- species_amt %>% filter(rel_max >= 10)

p_mass <- ggplot(mass, aes(mass_kda, y, colour = label)) +
  geom_line(linewidth = 0.8, key_glyph = "rect") +
  geom_text(data = mass_labels, aes(x = mass / 1000, y = rel_max + 4, label = species),
            inherit.aes = FALSE, vjust = 0, size = 3.6, fontface = "bold") +
  facet_grid(cols = vars(label)) +
  scale_colour_manual(values = cols, name = leg_title) +
  scale_y_continuous(breaks = c(0, 50, 100)) +
  coord_cartesian(xlim = xlim_mass, ylim = c(0, 112), expand = FALSE) +
  labs(x = "Mass (kDa)", y = "Relative intensity (%)") +
  facet_theme
p_mass

## ---- row 3, left: species abundance (dodged bars) ---------------------------------------------------
p_species <- ggplot(species_amt, aes(species, percent, fill = label)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_y_continuous(breaks = c(0, 50, 100)) +
  coord_cartesian(ylim = c(0, 105), expand = FALSE) +
  labs(x = NULL, y = "Species (%)") +
  theme_classic(base_size = base_size) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +      # four species labels need room
  guides(fill = "none")
p_species

## ---- row 3, right: charge-state abundance (dodged bars) ---------------------------------------------
# Charge states are assigned by hand from the raw m/z peaks (this ConA.hdf5 has no UniDec charge_data):
#   1) pick peaks in each raw spectrum (tallest point within +/- peak_win of its own m/z, at least peak_min % of the max)
#   2) give each peak to a species using the m/z windows in `rules` below
#   3) charge z = round(M / (m/z - 1.00728)) using that species' mass; peak height = abundance of that charge state
# Charge states from different species are added together, so one bar = every assigned peak with that charge.
peak_min <- 2                  # % of the tallest peak; smaller peaks are ignored
peak_win <- 0.01               # a peak is the tallest point within +/- 1 % of its m/z
z_tol    <- 0.15               # keep a peak only if M/(m/z - 1.00728) is within +/- z_tol of a whole number for its species
# (drops noise and peaks that belong to another species)

# top_n = NA keeps every peak in the window; top_n = 5 keeps only the 5 tallest peaks in the window
rules <- tribble(
  ~label,         ~species,   ~mz_lo, ~mz_hi, ~top_n,
  "HESI -50 eV",  "Monomer",  0,      4000,   NA,
  "HESI -50 eV",  "Tetramer", 4000,   5400,   NA,
  "HESI -125 eV", "Monomer",  0,      4000,   NA,
  "HESI -125 eV", "Tetramer", 4000,   5400,   NA,
  "HESI -125 eV", "Trimer",   5400,   Inf,    NA,
  "SSI",          "Monomer",  0,      Inf,    5
)

pick_peaks <- function(d) {
  d <- filter(d, y >= peak_min)                                            # y is already % of the tallest point
  keep <- map_lgl(seq_len(nrow(d)), ~ d$y[.x] == max(d$y[abs(d$mz - d$mz[.x]) <= peak_win * d$mz[.x]]))
  d[keep, ]
}

peaks <- mz %>%
  mutate(label = as.character(label)) %>%
  group_by(label) %>%
  group_modify(~ pick_peaks(.x)) %>%
  ungroup() %>%
  select(label, mz, y)

assigned <- rules %>%
  left_join(mutate(species, species = as.character(species)), by = "species") %>%
  mutate(hits = pmap(list(label, mz_lo, mz_hi, top_n, mass), function(l, lo, hi, n, M) {
    h <- peaks %>%
      filter(label == l, mz > lo, mz <= hi, between(mz, xlim_mz[1], xlim_mz[2])) %>%
      mutate(z_exact = M / (mz - 1.00728), charge = round(z_exact)) %>%
      filter(abs(z_exact - charge) <= z_tol)                                # must fit this species' mass
    if (!is.na(n)) h <- slice_max(h, y, n = n)                              # then keep the n tallest
    select(h, -label)
  })) %>%
  select(label, species, hits) %>%
  unnest(hits)

# the peaks used for the charge plot (offset = distance of z_exact from a whole number)
print(assigned %>% mutate(offset = round(z_exact - charge, 2), mz = round(mz), y = round(y, 1)) %>%
        select(label, species, mz, charge, offset, y), n = Inf)

# Bars: one per condition per charge state (dodged). Transparency = species: monomer most transparent, tetramer fully opaque.
# Where two species share a charge in the same condition (HESI -125 monomer/trimer, +7 to +13) they stack in one bar.
species_levels <- levels(species$species)
charge_keep    <- c(2:14, 19:24)           # charge states shown; the others are left out to save room
bw             <- 0.28                     # width of one bar on the charge axis
alpha_vals     <- c(Monomer = 1, Dimer = 0.8, Trimer = 0.65, Tetramer = 0.35)   # opacity per species

tot_max <- assigned %>%                                                    # per condition: tallest charge state (all species added) = 100 %
  group_by(label, charge) %>% summarise(t = sum(y), .groups = "drop") %>%
  group_by(label) %>% summarise(tmax = max(t), .groups = "drop")

n_cond <- nlevels(meta$label)

bars <- assigned %>%
  group_by(label, species, charge) %>% summarise(y = sum(y), .groups = "drop") %>%
  left_join(tot_max, by = "label") %>%
  mutate(y       = 100 * y / tmax,
         species = factor(species, levels = species_levels),
         label   = factor(label, levels = levels(meta$label))) %>%
  filter(charge %in% charge_keep) %>%
  arrange(label, charge, species) %>%
  group_by(label, charge) %>%
  mutate(ymax = cumsum(y), ymin = ymax - y) %>%                            # stack the species inside each bar
  ungroup() %>%
  mutate(pos  = match(charge, charge_keep) + (charge > 14),                # +1 leaves a gap where 15-18 were removed
         xmin = pos + (as.integer(label) - (n_cond + 1) / 2) * bw - bw / 2,
         xmax = xmin + bw,
         color = unname(cols[as.character(label)]))

# key across the top of the panel (grey swatches with the same opacities)
key <- tibble(species = species_levels[species_levels %in% unique(as.character(bars$species))]) %>%
  mutate(k = row_number(),
         xmin = 0.5 + (k - 1) * 6, xmax = xmin + 1.2, ymin = 112, ymax = 122, ymid = (ymin + ymax) / 2,
         species = factor(species, levels = species_levels))

p_charge <- ggplot() +
  geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = color, alpha = species), colour = NA) +
  geom_rect(data = key, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, alpha = species), fill = "grey20") +
  geom_text(data = key, aes(x = xmax + 0.25, y = ymid, label = species), hjust = 0, size = 3.6, fontface = "bold") +
  scale_alpha_manual(values = alpha_vals, guide = "none") +
  scale_fill_identity() +
  scale_x_continuous(breaks = match(charge_keep, charge_keep) + (charge_keep > 14), labels = charge_keep) +
  scale_y_continuous(breaks = c(0, 50, 100)) +
  coord_cartesian(xlim = c(0.4, max(bars$pos) + 0.6), ylim = c(0, 125), expand = FALSE) +
  labs(x = "Charge", y = "Abundance (%)") +
  theme_classic(base_size = base_size)
p_charge

## ---- join with patchwork ----------------------------------------------------------------------------
# one shared colour legend on the right of the whole figure (collected from the plots)
p_final <- (p_mz / p_mass / (p_species + p_charge + plot_layout(widths = c(1, 2)))) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag           = element_text(face = "bold", size = 20),
        legend.position    = "right",
        legend.text        = element_text(size = 12),
        legend.key.size    = unit(0.45, "cm"),
        legend.margin      = margin(0, 0, 0, 0),
        legend.box.spacing = unit(6, "pt"))
p_final

ggsave("C:/Users/ives435/OneDrive - PNNL/Figures_Misc/SSI_Paper_2026/R_Figures/Figure_ConA.png",
       p_final, units = "in", scale = 2, width = 7, height = 7, dpi = 200)