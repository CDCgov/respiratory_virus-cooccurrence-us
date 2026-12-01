fig_nb <- function(shapefile_FULL, MAIN_COL = "STATEFP", savefile = TRUE) {
  ## define spatial neighborhood ###############################################
  
  # Filter out replicated geometry (if exists)
  shapefile_FULL_nb_W <- shapefile_FULL |>
    filter(!DC_rep)
  
  # # Filter out geometries without neighbors (e.g., territories)
  # shapefile_FULL_nb_W <- shapefile_FULL_nb_W |>
  #   filter(!STUSPS %in% c("AK", "HI", "PR", "VI", "GU", "MP", "AS"))
  
  # The data
  Y <- shapefile_FULL_nb_W[[MAIN_COL]]
  
  # Compute neighbors using poly2nb (Queen's case)
  nb_list <- spdep::poly2nb(shapefile_FULL_nb_W, queen = TRUE, row.names = shapefile_FULL_nb_W$STUSPS)
  
  # Check if states/territories exist
  if (all(c("AK", "WA") %in% shapefile_FULL_nb_W$STUSPS)) {
    # Index
    index_AK  <- which(shapefile_FULL_nb_W$STUSPS == "AK")
    index_WA  <- which(shapefile_FULL_nb_W$STUSPS == "WA")
    # Manually add neighbors
    nb_list[[index_AK]] <- as.integer(c(index_WA))
    nb_list[[index_WA]] <- as.integer(c(nb_list[[index_WA]], index_AK))
  }
  if (all(c("HI", "CA") %in% shapefile_FULL_nb_W$STUSPS)) {
    # Index
    index_HI  <- which(shapefile_FULL_nb_W$STUSPS == "HI")
    index_CA  <- which(shapefile_FULL_nb_W$STUSPS == "CA")
    # Manually add neighbors
    nb_list[[index_HI]] <- as.integer(c(index_CA))
    nb_list[[index_CA]] <- as.integer(c(nb_list[[index_CA]], index_HI))
  }
  
  if (all(c("PR", "FL") %in% shapefile_FULL_nb_W$STUSPS)) {
    # Index
    index_PR  <- which(shapefile_FULL_nb_W$STUSPS == "PR")
    index_FL  <- which(shapefile_FULL_nb_W$STUSPS == "FL")
    # Manually add neighbors
    nb_list[[index_PR]] <- as.integer(c(index_FL))
    nb_list[[index_FL]] <- as.integer(c(nb_list[[index_FL]], index_PR))
  }
  
  if (all(c("VI", "PR") %in% shapefile_FULL_nb_W$STUSPS)) {
    # Index
    index_VI  <- which(shapefile_FULL_nb_W$STUSPS == "VI")
    index_PR  <- which(shapefile_FULL_nb_W$STUSPS == "PR")
    # Manually add neighbors
    nb_list[[index_VI]] <- as.integer(c(index_PR))
    nb_list[[index_PR]] <- as.integer(c(nb_list[[index_PR]], index_VI))
  }
  
  if (all(c("GU", "HI") %in% shapefile_FULL_nb_W$STUSPS)) {
    # Index
    index_GU  <- which(shapefile_FULL_nb_W$STUSPS == "GU")
    index_HI  <- which(shapefile_FULL_nb_W$STUSPS == "HI")
    # Manually add neighbors
    nb_list[[index_GU]] <- as.integer(c(index_HI))
    nb_list[[index_HI]] <- as.integer(c(nb_list[[index_HI]], index_GU))
  }
  
  if (all(c("MP", "HI") %in% shapefile_FULL_nb_W$STUSPS)) {
    # Index
    index_MP  <- which(shapefile_FULL_nb_W$STUSPS == "MP")
    index_HI  <- which(shapefile_FULL_nb_W$STUSPS == "HI")
    # Manually add neighbors
    nb_list[[index_MP]] <- as.integer(c(index_HI))
    nb_list[[index_HI]] <- as.integer(c(nb_list[[index_HI]], index_MP))
  }
  
  if (all(c("AS", "HI") %in% shapefile_FULL_nb_W$STUSPS)) {
    # Index
    index_AS  <- which(shapefile_FULL_nb_W$STUSPS == "AS")
    index_HI  <- which(shapefile_FULL_nb_W$STUSPS == "HI")
    # Manually add neighbors
    nb_list[[index_AS]] <- as.integer(c(index_HI))
    nb_list[[index_HI]] <- as.integer(c(nb_list[[index_HI]], index_AS))
  }
  
  # Check if "NYC" exists
  if ("NYC" %in% shapefile_FULL_nb_W$STUSPS) {
    # Index of NYC, NY and NJ
    index_NYC <- which(shapefile_FULL_nb_W$STUSPS == "NYC")
    index_NY  <- which(shapefile_FULL_nb_W$STUSPS == "NY")
    index_NJ  <- which(shapefile_FULL_nb_W$STUSPS == "NJ")
    # Manually add neighbors (NY and NJ) of NYC
    nb_list[[index_NYC]] <- as.integer(c(index_NY, index_NJ))
    if(length(index_NY) == 1) nb_list[[index_NY]]  <- as.integer(c(nb_list[[index_NY]], index_NYC))
    if(length(index_NJ) == 1) nb_list[[index_NJ]]  <- as.integer(c(nb_list[[index_NJ]], index_NYC))
  }
  
  # Convert the neighbors list to a spatial weights list with row-standardized weights
  nb_list_W <- spdep::nb2listw(nb_list, style = "W", zero.policy = TRUE)
  # Convert the neighbors list to a row standardized adjacency matrix
  nb_mat_W <- spdep::nb2mat(nb_list, style = "W", zero.policy = TRUE)
  # Set column and row names for clarity in the matrix
  colnames(nb_mat_W) <- rownames(nb_mat_W)
  
  ## neighborhood visualization (matrix) #######################################
  # Convert the neighbors list to a spatial weights list with binary weights
  nb_list_B <- spdep::nb2listw(nb_list, style = "B", zero.policy = TRUE)
  # Convert the neighbors list to a binary adjacency matrix
  nb_mat_B <- spdep::nb2mat(nb_list, style = "B", zero.policy = TRUE)
  # Set column and row names for clarity in the matrix
  colnames(nb_mat_B) <- rownames(nb_mat_B)
  
  # Add row and column sums to the matrix
  nb_mat_sum <- addmargins(nb_mat_B)
  
  # Plot the adjacency matrix using ggplot2
  p <- reshape2::melt(nb_mat_B) |>
    ggplot() +
    geom_tile(aes(x = Var1, y = Var2, fill = as.factor(value))) +
    scale_fill_brewer(palette = "Dark2") +
    # scale_fill_manual(values = setNames(colorRampPalette(c("#0057b7", RColorBrewer::brewer.pal(8, "Dark2")))(k_max + 1), 1:(k_max + 1))) +
    theme_bw(base_size = 15) +
    theme(axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    coord_equal()
  # save figure
  print( name_plot <- paste0("figure-temp/", "figure0-matrix-nb", ".png") )
  if(savefile) ggplot2::ggsave(file = name_plot, plot = p, width = 16, height = 9, type = "cairo")
  
  ## neighborhood visualization (map) ##########################################
  # Compute centroids of each geometry
  shapefile_FULL_nb_W <- shapefile_FULL_nb_W |>
    mutate(centroid = sf::st_centroid(geometry))
  
  # Initialize an empty data frame to store edge connections
  edges_list <- list()
  # Loop through each polygon to create edges based on neighbors
  for (i in seq_along(nb_list)) {
    # Check if there are valid neighbors
    if (length(nb_list[[i]]) > 1) {
      for (j in nb_list[[i]]) {
        # Append the edge information to the edges data frame
        edges_list[[length(edges_list) + 1]] <- data.frame(
          i = i,
          j = j,
          lon1 = sf::st_coordinates(shapefile_FULL_nb_W$centroid)[i, 1],
          lat1 = sf::st_coordinates(shapefile_FULL_nb_W$centroid)[i, 2],
          lon2 = sf::st_coordinates(shapefile_FULL_nb_W$centroid)[j, 1],
          lat2 = sf::st_coordinates(shapefile_FULL_nb_W$centroid)[j, 2]
        )
      }
    }
  }
  # Combine all rows into a single data frame
  df_edges <- do.call(rbind, edges_list)
  
  ## plot neighbors in map #####################################################
  # plot neighbors in map
  p <- shapefile_FULL_nb_W |>
    ggplot() +
    geom_sf(data = shapefile_FULL, fill = "gray50") +
    geom_sf(aes(geometry = geometry, fill = .data[[MAIN_COL]])) + # Plot the geometries
    geom_sf(aes(geometry = centroid), color = "black", size = 3, shape = 1, stroke = 2) + # Plot centroids
    geom_segment(data = df_edges, aes(x = lon1, y = lat1, xend = lon2, yend = lat2), color = "darkred", linewidth = 1) + # Plot edges
    theme_void()
  # save figure
  print( name_plot <- paste0("figure-temp/", "figure0-map-nb", ".png") )
  if(savefile) ggplot2::ggsave(file = name_plot, plot = p, width = 16, height = 9, type = "cairo")
  
  return(list(
    nb_list   = nb_list,
    nb_list_W = nb_list_W,
    nb_mat_W  = nb_mat_W,
    nb_list_B = nb_list_B,
    nb_mat_B  = nb_mat_B,
    Y         = Y
  ))
}
