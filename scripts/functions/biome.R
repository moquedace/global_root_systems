# WWF biome of a set of locations ----------------------------------------------
#
# One copy for the scripts that count or split the sites by biome (D95
# audit and chapter table, root:shoot ratio, transfer test). The caller
# attaches sf and dplyr; file_wwf (the WWF terrestrial ecoregions, Olson et
# al. 2001) comes from 00_config.R or the caller. biome_of() takes a table
# with loc, lon and lat (degrees) and returns loc, biome_code, biome and
# forest_biome (biomes 1 to 6 and mangroves).
# The shapefile is read once, when this file is sourced, with s2 off (planar
# point-in-polygon in longitude and latitude).
# This file never clears the workspace (it is sourced by other scripts).

if (!exists("file_wwf")) stop("define file_wwf (00_config.R) before sourcing biome.R")

biome_names <- c(
  `1` = "Tropical moist broadleaf forests", `2` = "Tropical dry broadleaf forests",
  `3` = "Tropical coniferous forests", `4` = "Temperate broadleaf and mixed forests",
  `5` = "Temperate conifer forests", `6` = "Boreal forests / taiga",
  `7` = "Tropical grasslands and savannas", `8` = "Temperate grasslands and savannas",
  `9` = "Flooded grasslands and savannas", `10` = "Montane grasslands and shrublands",
  `11` = "Tundra", `12` = "Mediterranean forests and scrub", `13` = "Deserts and xeric shrublands",
  `14` = "Mangroves", `98` = "Lakes", `99` = "Rock and ice"
)
forest_biomes <- c(1:6, 14)

sf::sf_use_s2(FALSE)
wwf <- sf::st_read(file_wwf, quiet = TRUE) %>% dplyr::select(BIOME) %>% sf::st_transform(4326)
biome_of <- function(x) {
  pts <- sf::st_as_sf(x %>% dplyr::distinct(loc, .keep_all = TRUE) %>% dplyr::select(loc, lon, lat),
                      coords = c("lon", "lat"), crs = 4326)
  sf::st_join(pts, wwf, join = sf::st_intersects, left = TRUE) %>%
    sf::st_drop_geometry() %>%
    dplyr::group_by(loc) %>%
    dplyr::summarise(biome_code = dplyr::first(BIOME), .groups = "drop") %>%
    dplyr::mutate(biome = unname(biome_names[as.character(biome_code)]),
                  forest_biome = biome_code %in% forest_biomes)
}
