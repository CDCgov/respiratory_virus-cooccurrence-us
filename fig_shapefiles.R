fig_shapefiles <- function(savefile = TRUE) {
  ## shapefiles for map ########################################################
  # read shapefiles
  # shapefile_USA <- sf::st_read("shapefile/usstateandterr/usstateandterr.shp") # large file: 34 MB
  shapefile_USA <- sf::st_read("shapefile/cb_2018_us_state_500k/cb_2018_us_state_500k.shp") # small file: 5 MB
  shapefile_USA <- shapefile_USA |>
    filter(!STUSPS %in% c("PR", "VI", "MP","AS")) # remove territories without data
  # only the columns needed
  shapefile_USA <- shapefile_USA |>
    select(STATEFP, STUSPS, NAME, geometry)
  
  # transform to non-flat map
  shapefile_FULL <- sf::st_transform(shapefile_USA,
                                     crs = "+proj=laea +lat_0=45 +lon_0=-100 +x_0=0 +y_0=0 +a=6370997 +b=6370997 +units=m +no_defs")
  
  ## custom map ################################################################
  # coordinate
  box_AK <- sf::st_bbox(c(xmin = -4358710, xmax = -1512170, ymin =  1466024, ymax =  3909687))
  box_HI <- sf::st_bbox(c(xmin = -5761986, xmax = -5451969, ymin = -1051923, ymax = -441867))
  box_PR <- sf::st_bbox(c(xmin =  3398354, xmax =  3664446, ymin = -2360368, ymax = -2225484))
  box_VI <- sf::st_bbox(c(xmin =  3676372, xmax =  3745421, ymin = -2281796, ymax = -2200183))
  box_MP <- sf::st_bbox(c(xmin = -8370000, xmax = -8320000, ymin =  4400000, ymax =  4420000))
  box_GU <- sf::st_bbox(c(xmin = -8511607, xmax = -8473122, ymin =  4401359, ymax =  4436953))
  box_AS <- sf::st_bbox(c(xmin = -8048451, xmax = -8020000, ymin = -3535000, ymax = -3510000))
  box_DC <- sf::st_bbox(c(xmin =  1950825, xmax =  1969386, ymin =  -415971.5, ymax = -393994.3))
  
  # cropping box
  shapefile_AK <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "AK") |> sf::st_crop(box_AK))
  shapefile_HI <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "HI") |> sf::st_crop(box_HI))
  shapefile_PR <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "PR") |> sf::st_crop(box_PR))
  shapefile_VI <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "VI") |> sf::st_crop(box_VI))
  shapefile_MP <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "MP") |> sf::st_crop(box_MP))
  shapefile_GU <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "GU") |> sf::st_crop(box_GU))
  shapefile_AS <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "AS") |> sf::st_crop(box_AS))
  shapefile_DC <- suppressWarnings(shapefile_FULL |> filter(STUSPS == "DC") |> sf::st_crop(box_DC))
  
  # only continental, including DC
  shapefile_continental <- shapefile_FULL |>
    filter(!STUSPS %in% c("AK","HI","PR","VI","MP","GU","AS"))
  
  # relocation by scale and shift
  relocate_geometry <- function(sf_obj, scale, shift) {
    ctr <- sf::st_centroid(sf::st_union(sf_obj)) # centroid anchor
    g_scaled <- (sf::st_geometry(sf_obj) - sf::st_geometry(ctr)) * scale + sf::st_geometry(ctr)
    sf::st_geometry(sf_obj) <- g_scaled + shift # scale and shift
    sf::st_crs(sf_obj) <- sf::st_crs(shapefile_FULL) # same transformation
    return(sf_obj)
  }
  
  # relocation each
  shapefile_AK <- relocate_geometry(shapefile_AK,  0.3, c( 1.0e6, -4.7e6))
  shapefile_HI <- relocate_geometry(shapefile_HI,  1.0, c( 5.0e6, -1.1e6))
  shapefile_PR <- relocate_geometry(shapefile_PR,  1.0, c(-2.4e6,  0.4e6))
  shapefile_VI <- relocate_geometry(shapefile_VI,  5.0, c(-2.2e6,  0.2e6))
  shapefile_MP <- relocate_geometry(shapefile_MP, 10.0, c( 9.1e6, -6.3e6))
  shapefile_GU <- relocate_geometry(shapefile_GU,  5.0, c( 9.3e6, -6.6e6))
  shapefile_AS <- relocate_geometry(shapefile_AS, 10.0, c( 9.2e6,  1.4e6))
  shapefile_DC <- relocate_geometry(shapefile_DC, 10.0, c( 0.4e6,  0.0e6))
  
  # flag duplicated DC for labeling in map
  shapefile_continental <- shapefile_continental |> mutate(DC_rep = FALSE)
  shapefile_AK <- shapefile_AK |> mutate(DC_rep = FALSE)
  shapefile_HI <- shapefile_HI |> mutate(DC_rep = FALSE)
  shapefile_PR <- shapefile_PR |> mutate(DC_rep = FALSE)
  shapefile_VI <- shapefile_VI |> mutate(DC_rep = FALSE)
  shapefile_MP <- shapefile_MP |> mutate(DC_rep = FALSE)
  shapefile_GU <- shapefile_GU |> mutate(DC_rep = FALSE)
  shapefile_AS <- shapefile_AS |> mutate(DC_rep = FALSE)
  shapefile_DC <- shapefile_DC |> mutate(DC_rep = TRUE)
  
  # all geometries
  shapefile_FULL <- rbind(shapefile_AK,
                          shapefile_HI,
                          shapefile_PR,
                          shapefile_VI,
                          shapefile_MP,
                          shapefile_GU,
                          shapefile_AS,
                          shapefile_DC,
                          shapefile_continental)
  
  ## plot custom map ###########################################################
  # plot custom map
  p <- shapefile_FULL |>
    ggplot() +
    geom_sf(aes(fill = STATEFP)) +
    geom_sf_text(data = shapefile_FULL |> filter(STUSPS %in% c("AK","HI","PR","VI","MP","GU","AS") | DC_rep | STUSPS != "DC"),
                 #data = shapefile_FULL |> filter(STUSPS %in% c("AK","HI","PR","VI","MP","GU","AS") | DC_rep),
                 aes(label = STUSPS)) +
    coord_sf(expand = FALSE) +
    theme_void()
  # save figure
  print( name_plot <- paste0("figure-temp/", "figure0-map", ".png") )
  if (savefile) ggplot2::ggsave(file = name_plot, plot = p, width = 16, height = 9, device = ragg::agg_png)
  
  return(shapefile_FULL)
}
