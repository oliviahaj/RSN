## Messing around with the JFSP seedling data and teh tree/young stand data

library(tidyverse)
# create a negate function
`%!in%` = Negate(`%in%`)


## Read in the overstory data
## Inventory data
trees <- read.csv("/Users/olhajek/Desktop/RSN/RSN_proj/Data/harmonized/RSN_CAFI_merged.csv")

## Tree ages## Tree agesdb_has_table()
ages <- read.csv("/Users/olhajek/Desktop/RSN/RSN_proj/Data/harmonized/continuous_tree_ages.csv") 

# some data cleaning
qaqc <- trees %>%
  filter(QAQC_Action %in% c("Flag_LastObsExtremeDip",
                            # going to keep this code in right now, but not quite how this code is fully being populated
                            # "Flag_NewGrowth_Maybe?", 
                            "Flag_LastObs_SpeciesGrowthSpike"))

qaqctrees <- trees %>%
  filter(UniqueID %in% qaqc$UniqueID)

trees.2 <- trees %>%
  filter(UniqueID %!in% qaqc$UniqueID) %>%
  # this is a single observation that is in the wrong year and doesn't seem quite right
  filter(UniqueID != "WCM2_14_2939")

#FUNCTIONS FOR TREE ALLOMETRY 
#Above DBH trees used in Alexander et al. 2012, equations from Yarie et al. 2007, function based on species and DBH (cm) measurement; output in g/tree
allom.dbh <- function(x, y) {
  treebiomass <- numeric(length(x)) 
  for (i in seq_along(x)) {
    if (x[i] == "BETNEO") {
      a <- 164.18
      b <- 2.29
    } else if (x[i] == "PICGLA") {
      a <- 96.77
      b <- 2.40
      # Making PICEA use the PICGLA allometry equations b/c PICEA is only at one site and no PICMAR recorded there, only PICMAR
    } else if (x[i] == "PICEA") {
      a <- 96.77
      b <- 2.40
    } else if (x[i] == "PICMAR") {
      a <- 271.46
      b <- 1.84
    } else if (x[i] == "POPTRE") {
      a <- 134.10
      b <- 2.26
    } else if (x[i] == "POPBAL") {
      a <- 133.71
      b <- 2.29
    } else if (x[i] == "LARLAR") {
      a <- 10^2.648
      b <- 0.715
    } else {
      a <- NA
      b <- NA
    }
    treebiomass[i] <- a * ((y[i])^b)
  }
  return(treebiomass) 
}


# decid vs. conifer set up
decid <- c("POPTRE", "BETNEO", "POPBAL")

# create a dataframe that has the deciduous index, plot and age
# for sites that only have one interval, need
# live trees
tree.summary.species <- trees.2 %>%
  mutate(above_dbh_biomass = allom.dbh(SPECIES, DBH)) %>%
  left_join(ages) %>%
  mutate(func_gp = ifelse(SPECIES %in% decid, "Decid_Broad", "Conifer")) %>%
  filter(DA!=0) %>%
  mutate(area.sampled = Plot.Area.M2 * sampled_plots_period, 
         BA = 0.00007854 * (DBH)^2) %>%
  group_by(func_gp,Year, PLOT, area.sampled) %>%
  summarize(n = n(), mean_dbh = mean(DBH, na.rm = T), se_dbh = sd(DBH, na.rm = T)/sqrt(n()), 
            ba = sum(BA, na.rm = T), mean_above_bio = sum(above_dbh_biomass, na.rm = TRUE)) %>%  
  ungroup() %>%
  mutate(across(where(is.numeric), \(x) replace_na(x, 0))) %>%
  mutate(dens = n/area.sampled, ba_m2 = ba/area.sampled, agb_m2 = mean_above_bio/area.sampled) %>%
  pivot_wider(id_cols = c(Year, PLOT, area.sampled),
              names_from = func_gp,
              values_from = c(dens, mean_dbh, se_dbh, ba_m2, agb_m2),
              names_glue = "{func_gp}_{.value}") %>%
  mutate(across(ends_with(c("_dens", "_ba_m2", "mean_dbh", "se_dbh", "agb_m2")), ~replace_na(.x, 0))) 

tree.summary <- trees.2 %>%
  mutate(above_dbh_biomass = allom.dbh(SPECIES, DBH)) %>%
  left_join(ages) %>%
  mutate(func_gp = ifelse(SPECIES %in% decid, "Decid_Broad", "Conifer")) %>%
  filter(DA!=0) %>%
  mutate(area.sampled = Plot.Area.M2 * sampled_plots_period, 
         BA = 0.00007854 * (DBH)^2) %>%
  group_by(Year, PLOT, area.sampled) %>%
  summarize(n = n(), mean_dbh = mean(DBH, na.rm = T), se_dbh = sd(DBH, na.rm = T)/sqrt(n()), 
            ba = sum(BA, na.rm = T), mean_above_bio = sum(above_dbh_biomass, na.rm = TRUE)) %>%  
  ungroup() %>%
  mutate(across(where(is.numeric), \(x) replace_na(x, 0))) %>%
  mutate(dens = n/area.sampled, ba_m2 = ba/area.sampled, agb_m2 = mean_above_bio/area.sampled) %>%
  select(-c(n, ba, mean_above_bio))

tree.sum <- left_join(tree.summary, tree.summary.species) %>%
  mutate(across(where(is.numeric), \(x) replace_na(x, 0))) %>%
  #Calculate relative deciduous density, relative deciduous biomass, and deciduous index
  mutate(rel_dens_decid = Decid_Broad_dens/dens, 
         rel_biomass_decid = Decid_Broad_agb_m2/agb_m2, 
         decid.index.msq = (rel_dens_decid + rel_biomass_decid)/2) %>%
  left_join(ages) %>%
  mutate(age2 = Year - age)
unique(tree.sum$PLOT)

## Seedling data
seeds <- read.csv('/Users/olhajek/Desktop/Understory/JFSP Seedlings & Understory/Savannah 2024 Understory/Data/JFSP_allseedlingsapling_2024.csv')
names <- read.csv('/Users/olhajek/Downloads/RSN_site_names (1).csv')

glimpse(seeds)
unique(seeds$site)
seed <- seeds %>%
  group_by(site, species) %>%
  summarize(mean_above = mean(count_above_dbh, na.rm = T), mean_below = mean(count_below_dbh, na.rm = T),
            sd_above = sd(count_above_dbh, na.rm = T), sd_below = sd(count_below_dbh, na.rm = T))%>%
  rename(prelimID = site) %>%
  left_join(names) %>%
  rename(PLOT = sitename)%>%
  #filter(PLOT %in% tree.sum$PLOT) %>%
  ungroup()#%>%
  #select(-c(prelimID, site_pkey))

glimpse(seed)

seed2 <- seed |>
  ungroup() |>
  pivot_wider(
    id_cols     = c(PLOT),
    names_from  = species,
    values_from = c(mean_above, mean_below, sd_above, sd_below),
    names_glue  = "{species}_{.value}"
  ) %>%
  mutate(decid.dens = betneo_mean_above+poptre_mean_above+betneo_mean_below+poptre_mean_below, 
         con.dens = picmar_mean_above + picmar_mean_below, 
         decid.above = betneo_mean_above+poptre_mean_above, 
         decid.below = betneo_mean_below+poptre_mean_below, 
         betneo.dens = betneo_mean_below + betneo_mean_above, 
         poptre.dens = poptre_mean_below+poptre_mean_above)

glimpse(seed2)

ggplot(seed2, aes(decid.dens, con.dens))+
  geom_point()+
  theme_bw()

ggplot(seed2, aes(decid.above, decid.below))+
  geom_point()+
  theme_bw()

ggplot(seed2, aes(decid.above, con.dens))+
  geom_point()+
  theme_bw()

ggplot(seed2, aes(picmar_mean_above, picmar_mean_below))+
  geom_point()+
  theme_bw()

ggplot(seed2, aes(decid.above, picmar_mean_below))+
  geom_point()+
  theme_bw()

ggplot(seed2, aes(poptre.dens, con.dens))+
  geom_point()+
  theme_bw()

ggplot(seed2, aes(betneo.dens, con.dens))+
  geom_point()+
  theme_bw()

# Join
tree.seed <- left_join(tree.sum, seed2) 

# graph 
glimpse(tree.seed)

ggplot(tree.seed, aes(decid.index.msq, con.dens, color = log(decid.dens)))+
  geom_point()+
  theme_bw()

ggplot(tree.seed, aes(Decid_Broad_ba_m2, con.dens, color = decid.dens))+
  geom_point()+
  scale_color_viridis_c(option = "mako", direction = -1)+
  theme_bw() 

ggplot(tree.seed, aes(Decid_Broad_ba_m2, decid.dens, color = con.dens))+
  geom_point()+
  scale_color_viridis_c(option = "mako", direction = -1)+
  theme_bw() 

# traj
traj <- read.csv('/Users/olhajek/Desktop/Understory/JFSP Seedlings & Understory/Natural Seedling Data - 2017 and 2024/trajectories.2024.clean_all.csv')

traj2 <- traj %>%
  mutate(prelimID = paste(burn, site, sep = "")) %>%
  left_join(names) %>%
  rename(PLOT = sitename)

seedie <- left_join(seed2, traj2) %>%
  rename(decid.index.msq.seed = decid.index.msq, 
         rel_dens_decid.seed = rel_dens_decid) %>%
  select(c(PLOT, decid.index.msq.seed, con.dens, rel_dens_decid.seed))
glimpse(seedie)


tree.seed2 <- left_join(tree.sum, seedie)  
glimpse(tree.seed2)


ggplot(tree.seed2, aes(decid.index.msq, decid.index.msq.seed)) +
  geom_point()+
  theme_bw()

# add in drivers
drivers <- read.csv('/Users/olhajek/Desktop/RSN/RSN_proj/Data/2026 Data/RSN_Site/RSN_Climate_Site_characteristcs.csv') 

tree.seed3 <- left_join(tree.seed2, drivers)
glimpse(tree.seed3)

ggplot(tree.seed3, aes(decid.index.msq, decid.index.msq.seed, color = topo_moist_PC1)) +
  geom_point()+
  theme_bw()

ggplot(tree.seed3, aes(decid.index.msq, decid.index.msq.seed, color = con.dens)) +
  geom_point(size = 2)+
  scale_color_viridis_c(option = "viridis", direction = -1)+
  theme_bw(base_size = 16)


ggplot(tree.seed3, aes(decid.index.msq, decid.index.msq.seed, color = rel_dens_decid.seed)) +
  geom_point(size = 2)+
  scale_color_viridis_c(option = "viridis", direction = -1)+
  theme_bw()+
  theme_bw(base_size = 16)


ggplot(tree.seed3, aes(Decid_Broad_agb_m2, decid.index.msq.seed, color = rel_dens_decid.seed, group = PLOT)) +
  geom_point()+
  geom_line()+
  scale_color_viridis_c(option = "viridis", direction = -1)+
  theme_bw() +
  xlim(0,6000)


# all the years
jfsp <- read.csv("/Users/olhajek/Desktop/Understory_Data/Env_drivers/JFSP_synthesized_drivers.csv")
glimpse(jfsp)

jfsp2 <- jfsp %>%
  rename(prelimID = site_id) %>%
  select(c(prelimID, BS_2008, decid_dens_2008,BS_2017, decid_dens_2017,
           BS_2024, decid_dens_2024)) %>%
  pivot_longer(
    cols          = -prelimID,
    names_pattern = "(.*)_(\\d{4})",
    names_to      = c(".value", "year"),
    names_transform = list(year = as.integer)
  ) %>%
  rename(decid = decid_dens) %>%
  # left_join(names) %>%
  # filter(!is.na(sitename)) %>%
  mutate(seed.dens = BS + decid, decid_prop = decid/seed.dens)

ggplot(jfsp2, aes(year, seed.dens, color = decid_prop, group = prelimID))+
  geom_point()+
  geom_line()+
  scale_color_viridis_c(option = "mako", direction = -1)+
  theme_bw()

ggplot(jfsp2, aes(year, decid, color = decid_prop, group = prelimID))+
  geom_point()+
  geom_line()+
  scale_color_viridis_c(option = "mako", direction = -1)+
  theme_bw()

ggplot(jfsp2, aes(year, BS, color = decid_prop, group = prelimID))+
  geom_point()+
  geom_line()+
  scale_color_viridis_c(option = "mako", direction = -1)+
  theme_bw()


ggplot(jfsp2, aes(decid, BS, color = as.factor(year), group = prelimID))+
  geom_point()+
  geom_line()+
  #scale_color_viridis_c(option = "mako", direction = -1)+
  theme_bw()

jfsp.trees <- tree.sum %>%
  filter(PLOT %in% jfsp2$sitename)

jfsp.3 <- jfsp2 %>%
  mutate(sample.pd = case_when(
    year == 2008 ~ 1, 
    year == 2024 ~ 3,
    TRUE ~ 2
  )) %>%
  rename(PLOT = sitename) %>%
  left_join(jfsp.trees) %>%
  mutate(across(c(Conifer_dens, Decid_Broad_dens, Decid_Broad_agb_m2 ), ~ replace_na(.x, 0)))
  

glimpse(jfsp.3)

ggplot(jfsp.3, aes(decid, Decid_Broad_dens, color = log(BS), group= PLOT)) +
  geom_point()+
  geom_line()+
  scale_color_viridis_c(option = "mako", direction = -1)+
  theme_bw()

ggplot(jfsp.3, aes(decid, Decid_Broad_dens, color = as.factor(sample.pd), group= PLOT)) +
  geom_point()+
  geom_line()+
  theme_bw()

ggplot(jfsp.3, aes(BS, Conifer_dens, color = as.factor(sample.pd), group= PLOT)) +
  geom_point()+
  geom_line()+
  theme_bw()

ggplot(jfsp.3, aes(Decid_Broad_agb_m2, BS, color = as.factor(sample.pd), group= PLOT)) +
  geom_point()+
  geom_line()+
  theme_bw() +
  #facet_wrap(~sample.pd, scales = "free") 
  xlim(0, 1200)


# ratios
jfsp.3$seed.ratio <- jfsp.3$BS/jfsp.3$decid
ggplot(jfsp.3, aes(decid.index.msq, seed.ratio, group = PLOT))+
  geom_line()+
  geom_point()+
  theme_bw()

