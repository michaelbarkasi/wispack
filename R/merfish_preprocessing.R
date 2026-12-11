# Functions for preprocessing MERFISH data. 
# 
# Warning: These were written for "in house" use by Michael Barkasi, and are not intended or meant for general use. You 
#   can try them, but they may not work for your data and aren't documented in a user-friendly way. 
#
# Needs package hdf5r installed for HDF5 file reading

# Functions to load raw data ###########################################################################################

# Helper function, make rotation matrix
rot_matrix <- function(
    theta               # angle to rotate coordinates, in radians
  ) {
    return(
      matrix(
        c(cos(theta), sin(theta), -sin(theta), cos(theta)), 
        nrow = 2, 
        byrow = TRUE
        )
      )
  }

# Helper function, matrix transform
matrix_transform <- function(
    coord,              # Set of coordinates to rotate, columns as dimensions, rows as points
    transform           # A matrix, or angle in radians
  ) {
    if (is.null(dim(transform))) transform <- rot_matrix(transform)
    return(as.matrix(coord) %*% t(transform))
  }

# Helper function for parameterized affine transforms
# ... not currently used, leaving here for future utility
affine <- function(
    coord,              # Set of coordinates to rotate, columns as dimensions, rows as points
    scale_H = 1,
    scale_W = 1,
    theta   = 0,        # angle to rotate coordinates, in radians
    shear_x = 0,
    shear_y = 0
  ) {
    scale_matrix <- matrix(c(scale_W, 0, 0, scale_H), nrow = 2)
    rot_matrix <- rot_matrix(theta)
    shear_matrix <- matrix(c(1, shear_y, shear_x, 1), nrow = 2)
    return(as.matrix(coord) %*% t(scale_matrix %*% rot_matrix %*% shear_matrix))
  }

# Helper function to load and parse data, HDF5
parse_hdf5 <- function(
    file_path,
    mouse_num,
    z_view_bottom = TRUE,
    raw           = TRUE,                    # Grab normalized transcript counts, or raw ones?
    ROI_only      = TRUE,                    # Grab all transcripts, or just those in ROI?
    remove_L1     = TRUE,                    # Exclude transcripts in layer 1?
    ROIname       = "Primary auditory area",
    drop_blanks   = TRUE
  ) {
    
    # Load data
    file <- hdf5r::H5File$new(file_path, mode = "r")
    if (!raw) warning("Using normalized counts for hdf5 parsing")
    # Cell type codes for each cell
    if (file$exists("/obs/MapMyCells_class/")) {
      celltype_MMC        <- file[["/obs/MapMyCells_class/codes"]][] + 1          # Starts at 0, want numbers to match category names
      celltype_names      <- gsub("^...", "", file[["/obs/MapMyCells_class/categories"]][])
      celltype_names[celltype_names == " Transcripts (filtered)"] <- "TSCRPT_filtered"
      celltype_names[celltype_names == " Bootstrapping Probability (filtered)"] <- "filtered"
    } else {
      celltype_MMC        <- c("unknown") 
      celltype_names      <- c("unknown") 
    }
    if (file$exists("/obs/MapMyCells_class/")) {
      cellsubclass_MMC    <- file[["/obs/MapMyCells_subclass/codes"]][] + 1   # Starts at 0, want numbers to match category names
      cellsubclass_names  <- gsub("^...", "", file[["/obs/MapMyCells_subclass/categories"]][])
      cellsubclass_names[cellsubclass_names == " Bootstrapping Probability (filtered)"] <- "filtered"
    } else {
      cellsubclass_MMC    <- c("unknown") 
      cellsubclass_names  <- c("unknown") 
    }
    if (file$exists("/obs/MapMyCells_class/")) {
      cellsupertype_MMC   <- file[["/obs/MapMyCells_supertype/codes"]][] + 1 # Starts at 0, want numbers to match category names
      cellsupertype_names <- gsub("^...", "", file[["/obs/MapMyCells_supertype/categories"]][])
      cellsupertype_names[cellsupertype_names == " Bootstrapping Probability (filtered)"] <- "filtered"
    } else {
      cellsupertype_MMC   <- c("unknown")
      cellsupertype_names <- c("unknown") 
    }
    
    # Gene names
    if (file$exists("/var/Genes")) nonblanks <- file[["/var/Genes"]][]
    else nonblanks <- TRUE
    barcode_names  <- file[["/var/_index"]][]
    gene_names     <- barcode_names[nonblanks]
    
    # Raw transcript counts, rows are cells, columns genes
    if (raw) transcript_counts_raw    <- t(file[["/raw/X"]][,])     # should have integer elements, not normalized
    else transcript_counts_raw        <- t(file[["/X"]][,])             # should have integer elements, normalized for MapMyCells
    if (drop_blanks) {
      transcript_counts_raw           <- transcript_counts_raw[, nonblanks]  # drop blanks
      colnames(transcript_counts_raw) <- gene_names  
    } else {
      colnames(transcript_counts_raw) <- barcode_names
    }
    n_cells                           <- nrow(transcript_counts_raw)
    
    # Grab rows for cortical layers
    ROI_names <- list(
      LL1  = paste0("/obs/ROI__Left ",  ROIname, ", layer 1"),
      LL23 = paste0("/obs/ROI__Left ",  ROIname, ", layer 2/3"),
      LL4  = paste0("/obs/ROI__Left ",  ROIname, ", layer 4"),
      LL5  = paste0("/obs/ROI__Left ",  ROIname, ", layer 5"),
      LL6a = paste0("/obs/ROI__Left ",  ROIname, ", layer 6a"),
      LL6b = paste0("/obs/ROI__Left ",  ROIname, ", layer 6b"),
      RL1  = paste0("/obs/ROI__Right ", ROIname, ", layer 1"),
      RL23 = paste0("/obs/ROI__Right ", ROIname, ", layer 2/3"),
      RL4  = paste0("/obs/ROI__Right ", ROIname, ", layer 4"),
      RL5  = paste0("/obs/ROI__Right ", ROIname, ", layer 5"),
      RL6a = paste0("/obs/ROI__Right ", ROIname, ", layer 6a"),
      RL6b = paste0("/obs/ROI__Right ", ROIname, ", layer 6b")
    )
    L1_mask  <- file[[ROI_names[["LL1"]]]][]  | file[[ROI_names[["RL1"]]]][]
    L23_mask <- file[[ROI_names[["LL23"]]]][] | file[[ROI_names[["RL23"]]]][]
    L4_mask  <- file[[ROI_names[["LL4"]]]][]  | file[[ROI_names[["RL4"]]]][]
    L5_mask  <- file[[ROI_names[["LL5"]]]][]  | file[[ROI_names[["RL5"]]]][]
    L6a_mask <- file[[ROI_names[["LL6a"]]]][] | file[[ROI_names[["RL6a"]]]][]
    L6b_mask <- file[[ROI_names[["LL6b"]]]][] | file[[ROI_names[["RL6b"]]]][]
    layer    <- rep("notROI", n_cells)
    layer[L1_mask]  <- "L1"
    layer[L23_mask] <- "L23"
    layer[L4_mask]  <- "L4"
    layer[L5_mask]  <- "L5"
    layer[L6a_mask] <- "L6a"
    layer[L6b_mask] <- "L6b"
    layer           <- as.factor(layer)
    
    # Grab rows for left and right hemisphere
    left_mask <- file[[ROI_names[["LL1"]]]][] | 
      file[[ROI_names[["LL23"]]]][] | 
      file[[ROI_names[["LL4"]]]][] | 
      file[[ROI_names[["LL5"]]]][] | 
      file[[ROI_names[["LL6a"]]]][] | 
      file[[ROI_names[["LL6b"]]]][]
    right_mask <- file[[ROI_names[["RL1"]]]][] | 
      file[[ROI_names[["RL23"]]]][] | 
      file[[ROI_names[["RL4"]]]][] | 
      file[[ROI_names[["RL5"]]]][] | 
      file[[ROI_names[["RL6a"]]]][] | 
      file[[ROI_names[["RL6b"]]]][]
    hemisphere             <- rep("notROI", n_cells)
    hemisphere[left_mask]  <- "left"
    hemisphere[right_mask] <- "right"
    hemisphere             <- as.factor(hemisphere)
    
    # Grab metadata and form columns
    age        <- as.factor(rep(as.integer(sub("P", "", file[["/uns/info/metadata/age"]][])), n_cells))
    sex        <- as.factor(rep(file[["/uns/info/metadata/sex"]][], n_cells))
    strain     <- as.factor(rep(file[["/uns/info/metadata/strain"]][], n_cells))
    experience <- as.factor(rep(file[["/uns/info/metadata/treatment"]][], n_cells))
    
    # Grab spatial coordinates and form columns 
    # ... units are in microns (um)
    # ... x_max <- file[["/obs/max_x"]][] 
    # ... x_min <- file[["/obs/min_x"]][]
    # ... y_max <- file[["/obs/max_y"]][] 
    # ... y_min <- file[["/obs/min_y"]][]
    x_coord <- file[["/obs/center_x"]][]
    y_coord <- file[["/obs/center_y"]][]
    
    # Assign a number to the mouse
    mouse <- as.factor(rep(mouse_num, n_cells))
    
    # Reorient spatial coordinates of whole slice 
    # ... center around middle of L5 left cortical area
    L5_left_mask     <- L5_mask & left_mask
    x_coord          <- x_coord - mean(x_coord[L5_left_mask])
    y_coord          <- y_coord - mean(y_coord[L5_left_mask])
    # ... align x axis and line through L5 cortical regions
    L5_right_mask    <- L5_mask & right_mask
    right_xlarger    <- mean(x_coord[L5_right_mask]) > mean(x_coord[L5_left_mask])
    tilt_slope       <- mean(y_coord[L5_right_mask]) / mean(x_coord[L5_right_mask])
    if (tilt_slope < 0) {
      y_tilt_radians <- -atan(-tilt_slope)
    } else {
      y_tilt_radians <- atan(tilt_slope)
    }
    aligned_coord <- matrix_transform(
      coord = cbind(x_coord, y_coord), 
      transform = y_tilt_radians
    )
    # ... save transformed coordinates 
    x_coord <- aligned_coord[, 1]
    y_coord <- aligned_coord[, 2]
    # ... align y axis and perpendicular bisection of cortical regions 
    x_coord <- x_coord - mean(x_coord[L5_mask])
    # ... make sure anterior is up
    if (z_view_bottom) {
      if (right_xlarger) anterior_up <- FALSE
      else anterior_up <- TRUE
    } else {
      if (right_xlarger) anterior_up <- TRUE
      else anterior_up <- FALSE
    }
    if (!anterior_up) y_coord   <- -y_coord
    # ... make sure right is positive
    if (!right_xlarger) x_coord <- -x_coord
    # ... push into positive quadrant corner
    x_coord <- x_coord - min(x_coord)
    y_coord <- y_coord - min(y_coord)
    
    # Make data frame
    transcript_counts <- data.frame(
      mouse, 
      celltype_MMC, cellsubclass_MMC, cellsupertype_MMC, 
      hemisphere, layer, 
      age, sex, 
      strain, experience, 
      x_coord, y_coord,
      transcript_counts_raw 
    )
    rownames(transcript_counts) <-file[["/obs/_index"]][]
    
    # Make plot of whole cortical slice 
    layer_colors <- c("notROI" = "gray", "L1" = "gray4", "L23" = "tomato1", "L4" = "orange", "L5" = "springgreen2", "L6a" = "steelblue1", "L6b" = "purple") 
    slice_plot <- ggplot(transcript_counts, aes(x = x_coord, y = y_coord, color = factor(layer))) +
      geom_point() +
      scale_color_manual(values = layer_colors) +
      labs(title = paste("Mouse", mouse_num), color = "Layer") +
      theme_minimal() + theme(legend.position = "none")
    
    # Prune to just ROI
    if (ROI_only) {
      transcript_counts <- transcript_counts[hemisphere != "notROI",]
    }
    
    # Replace cell type number with cell type name
    transcript_counts$cellsubclass_MMC  <- cellsubclass_names[transcript_counts$cellsubclass_MMC]
    transcript_counts$cellsupertype_MMC <- cellsupertype_names[transcript_counts$cellsupertype_MMC]
    transcript_counts$celltype_MMC      <- celltype_names[transcript_counts$celltype_MMC]
    
    # Convert to factor 
    transcript_counts$celltype_MMC      <- as.factor(transcript_counts$celltype_MMC)
    
    # Remove Layer 1
    if (remove_L1) {
      L1_mask           <- transcript_counts$layer == "L1"
      transcript_counts <- transcript_counts[!L1_mask,]
    }
    
    # Release file
    file$close_all()
    
    return(list(transcript_counts = transcript_counts, slice_plot = slice_plot))
    
  }

# Helper function to load and parse data, csv
parse_csv <- function(
    file_path,
    mouse_num,
    z_view_bottom = TRUE,
    remove_L1     = TRUE       # Exclude transcripts in layer 1?  
  ) {
    
    # Load data
    file <- data.table::fread(file_path, showProgress = FALSE)
    
    # Make transcript count column
    # ... rows in "file" are transcripts
    n_transcripts <- nrow(file)
    transcript_counts_raw <- rep(1, n_transcripts)
    
    # Make layer column 
    layer <- file$roi_labels
    layer[layer == "Primary auditory area, layer 1"] <- "L1"
    layer[layer == "Primary auditory area, layer 2/3"] <- "L23"
    layer[layer == "Primary auditory area, layer 4"] <- "L4"
    layer[layer == "Primary auditory area, layer 5"] <- "L5"
    layer[layer == "Primary auditory area, layer 6a"] <- "L6a"
    layer[layer == "Primary auditory area, layer 6b"] <- "L6b"
    layer <- as.factor(layer)
    
    # Make hemisphere column
    hemisphere <- as.factor(file$hemi_labels)
    
    # Make list of ages 
    age_list <- list(
      "/Users/michaelbarkasi/Library/CloudStorage/OneDrive-WashingtonUniversityinSt.Louis/projects_Oviedo_lab/_molecular_mechanisms_of_ACx_lateralization/data_ACx_transcripts/transcripts-CCFreg_ACxDev1_CBA_CaJ_FFPE_P12_z0-3.csv" = 12,
      "/Users/michaelbarkasi/Library/CloudStorage/OneDrive-WashingtonUniversityinSt.Louis/projects_Oviedo_lab/_molecular_mechanisms_of_ACx_lateralization/data_ACx_transcripts/transcripts-CCFreg_ACxDev1_CBA_CaJ_FFPE_P18.csv" = 18,
      "/Users/michaelbarkasi/Library/CloudStorage/OneDrive-WashingtonUniversityinSt.Louis/projects_Oviedo_lab/_molecular_mechanisms_of_ACx_lateralization/data_ACx_transcripts/transcripts-CCFreg_ACxDev1_CBA_CaJ_FFPE_P7.csv" = 7,
      "/Users/michaelbarkasi/Library/CloudStorage/OneDrive-WashingtonUniversityinSt.Louis/projects_Oviedo_lab/_molecular_mechanisms_of_ACx_lateralization/data_ACx_transcripts/transcripts-CCFreg_ACxDev1_CBA_CaJ_P12.csv" = 12, 
      "/Users/michaelbarkasi/Library/CloudStorage/OneDrive-WashingtonUniversityinSt.Louis/projects_Oviedo_lab/_molecular_mechanisms_of_ACx_lateralization/data_ACx_transcripts/transcripts-CCFreg_ACxDev1_CBA_CaJ_P18.csv" = 18
    )
    
    # Grab metadata and form columns
    age <- as.factor(rep(age_list[[file_path]], n_transcripts))
    sex <- as.factor(rep("male", n_transcripts))
    strain <- as.factor(rep("CBA-CAJ", n_transcripts))
    experience <- as.factor(rep("control", n_transcripts))
    
    # Grab spatial coordinates and form columns 
    # ... units are in microns (um)
    x_coord <- file$global_x
    y_coord <- file$global_y
    
    # Assign a number to the mouse
    mouse <- as.factor(rep(mouse_num, n_transcripts))
    
    # Reorient spatial coordinates of whole slice 
    L5_mask <- layer == "L5"
    left_mask <- hemisphere == "left"
    right_mask <- hemisphere == "right"
    # ... center around middle of L5 left cortical area
    L5_left_mask <- L5_mask & left_mask
    x_coord <- x_coord - mean(x_coord[L5_left_mask])
    y_coord <- y_coord - mean(y_coord[L5_left_mask])
    # ... align x axis and line through L5 cortical regions
    L5_right_mask <- L5_mask & right_mask
    right_xlarger <- mean(x_coord[L5_right_mask]) > mean(x_coord[L5_left_mask])
    tilt_slope <- mean(y_coord[L5_right_mask]) / mean(x_coord[L5_right_mask])
    if (tilt_slope < 0) {
      y_tilt_radians <- -atan(-tilt_slope)
    } else {
      y_tilt_radians <- atan(tilt_slope)
    }
    aligned_coord <- matrix_transform(
      coord = cbind(x_coord, y_coord), 
      transform = y_tilt_radians
    )
    # ... save transformed coordinates 
    x_coord <- aligned_coord[, 1]
    y_coord <- aligned_coord[, 2]
    # ... align y axis and perpendicular bisection of cortical regions 
    x_coord <- x_coord - mean(x_coord[L5_mask])
    # ... make sure anterior is up
    if (z_view_bottom) {
      if (right_xlarger) anterior_up <- FALSE
      else anterior_up <- TRUE
    } else {
      if (right_xlarger) anterior_up <- TRUE
      else anterior_up <- FALSE
    }
    if (!anterior_up) y_coord <- -y_coord
    # ... make sure right is positive
    if (!right_xlarger) x_coord <- -x_coord
    # ... push into positive quadrant corner
    x_coord <- x_coord - min(x_coord)
    y_coord <- y_coord - min(y_coord)
    
    # Make celltype columns
    cell_id <- file$cell_id
    celltype_MMC <- as.factor(rep("unknown", n_transcripts))
    celltype <- rep("intracellular", n_transcripts)
    celltype[file$cell_id == -1] <- "extracellular"
    celltype <- as.factor(celltype)
    celltype <- relevel(celltype, ref = "intracellular")
    
    # Make gene column 
    trscrpt_gene_symb <- file$gene
    
    # Make data frame
    transcript_counts <- data.frame(
      mouse, 
      celltype_MMC, celltype, cell_id, 
      hemisphere, layer, 
      age, sex, 
      strain, experience, 
      x_coord, y_coord,
      transcript_counts_raw, 
      trscrpt_gene_symb
    )
    
    # Make plot of whole cortical slice 
    transcript_counts_downsampled <- transcript_counts[.thin_rows(nrow(transcript_counts), 10000),]
    layer_colors <- c("notROI" = "gray", "L1" = "gray4", "L23" = "tomato1", "L4" = "orange", "L5" = "springgreen2", "L6a" = "steelblue1", "L6b" = "purple") 
    slice_plot <- ggplot(transcript_counts_downsampled, aes(x = x_coord, y = y_coord, color = factor(layer))) +
      geom_point() +
      scale_color_manual(values = layer_colors) +
      labs(title = paste("Mouse", mouse_num), color = "Layer") +
      theme_minimal() + theme(legend.position = "none")
    
    # Remove Layer 1
    if (remove_L1) {
      L1_mask <- transcript_counts$layer == "L1"
      transcript_counts <- transcript_counts[!L1_mask,]
    }
    
    return(list(transcript_counts = transcript_counts, slice_plot = slice_plot))
    
  }

#' Load and parse data, HDF5
#' 
#' Loads MERFISH data from an HDF5 file, or multiple files in a directory, and combines them into a single data frame. This function was written for "in house" use by Michael Barkasi, and was not intended for general use. You can try it, but it may not work for your data and isn't documented in a user-friendly way.
#' 
#' @param data_path Path to the directory containing the HDF5 files
#' @param remove_L1 Logical, whether to exclude cells in layer 1 (default is TRUE)
#' @param ROIname Name of the region of interest (default is "Primary auditory area")
#' @param ROI_only Logical, whether to include only cells in the specified ROI (default is TRUE)
#' @param raw Logical, whether to use raw transcript counts vs normalized ones (default is TRUE)
#' @param drop_blanks Logical, whether to drop blank barcodes (default is TRUE)
#' @param load_first_file_only Logical, whether to load only the first file found (default is FALSE)
#' @param verbose Logical, whether to print progress messages (default is TRUE)
#' @return A list containing the combined count data and a list of slice plots for each mouse
#' @examples
#' \dontrun{
#' # Not runnable without real MERFISH HDF5 files on disk (and the 'hdf5r' package):
#' # this reads every "*_withCCF.hdf5" file in data_path and combines them.
#' md <- make_count_data("path/to/hdf5/files")
#' str(md$count_data)
#' }
#' @export
make_count_data <- function(
    data_path, 
    remove_L1            = TRUE,
    ROIname              = "Primary auditory area",
    ROI_only             = TRUE,
    raw                  = TRUE,
    drop_blanks          = TRUE,
    load_first_file_only = FALSE,
    verbose              = TRUE
  ) {

    if (!requireNamespace("hdf5r", quietly = TRUE)) {
      stop("make_count_data() requires the 'hdf5r' package to read HDF5 files. Install it with install.packages(\"hdf5r\").")
    }

    # Get a list of all HDF5 files in the "data" folder
    files <- list.files(
      path = data_path, # Defined in the main script
      pattern = "\\_withCCF.hdf5$", 
      full.names = TRUE
    )
    files_short <- basename(files)
    names(files) <- paste("mouse", seq_along(files)) # These numbers will correspond to the ran levels assigned latter
    names(files_short) <- names(files)
    if (load_first_file_only) {
      files <- files[1]
      files_short <- files_short[1]
      }
    if (verbose) {
      .snk_report("Loading raw data")
      .snk_horizontal_rule(reps = .snk_simple_break_reps)
      .snk_report_progress(paste("Found", length(files), "HDF5 files."))
      .snk_print_var_list("File names",files_short)
    }
    
    # Loop through each file and parse it
    cat("Loading and parsing file for mouse number: ")
    mean_rates <- c()
    cells_per_mouse <- c()
    slice_plots <- list()
    for (f in seq_along(files)) {
      if (f < length(files)) cat(f, ", ", sep="")
      else cat(f, "\n")
      assign(
        paste0("mouse", f), 
        parse_hdf5(
          file_path   = files[f], 
          mouse_num   = f, 
          raw         = raw, 
          ROI_only    = ROI_only, 
          remove_L1   = remove_L1, 
          ROIname     = ROIname, 
          drop_blanks = drop_blanks
          )
        )
      slice_plots[[paste0("slice_plot", f)]] <- get(paste0("mouse", f))$slice_plot
      assign(paste0("mouse", f), get(paste0("mouse", f))$transcript_counts)
      ind_var_fields <- which(colnames(get(paste0("mouse", f))) %in% c(
        "mouse", 
        "celltype_MMC", "cellsubclass_MMC", "cellsupertype_MMC", 
        "hemisphere", "layer", 
        "age", "sex", 
        "strain", "experience",
        "x_coord", "y_coord"))
      noise_columns   <- grep("_noise$", colnames(get(paste0("mouse", f))), value = FALSE)
      mean_rates      <- c(mean_rates, mean(as.matrix(get(paste0("mouse", f))[,-c(ind_var_fields, noise_columns)])))
      cells_per_mouse <- c(cells_per_mouse, nrow(get(paste0("mouse", f))))
    }
    
    # Check the mean of each run to see if there's some reason to suspect a systematic difference
    if (verbose) {
      .snk_print_vec("Mean transcript counts per cell for each mouse", mean_rates)
      .snk_print_vec("Mean of means", mean(mean_rates))
      .snk_print_vec("Standard deviation of means", sd(mean_rates))
    }
    
    # Combine data from all mice, keeping only columns common to all files
    all_columns     <- lapply(1:length(files), function(f) colnames(get(paste0("mouse", f))))
    common_columns  <- Reduce(intersect, all_columns)
    dropped_columns <- setdiff(Reduce(union, all_columns), common_columns)
    if (length(dropped_columns) > 0) {
      warning(
        "Dropping columns not common to all mice: ", 
        paste(dropped_columns, collapse = ", ")
      )
    }
    count_data <- data.frame()
    for (f in 1:length(files)) {
      count_data <- rbind(count_data, get(paste0("mouse", f))[, common_columns])
      rm(list = paste0("mouse", f))
    }
    count_data$hemisphere <- droplevels(count_data$hemisphere)
    count_data$hemisphere <- relevel(count_data$hemisphere, ref = "left")
    count_data$age        <- factor(count_data$age, levels = sort(as.integer(levels(count_data$age))))
    
    # Print summary
    if (verbose) {
      .snk_print_table(
        "Total cells by type (Map My Cells)", 
        table(count_data$celltype_MMC),
        head = FALSE,
        initial_breaks = 1
      )
      .snk_print_vec("Number of mice", length(files))
      .snk_print_vec("Cells per mouse", cells_per_mouse)
      .snk_print_vec("Means cells per mouse", mean(cells_per_mouse))
      .snk_print_vec("Total cells", nrow(count_data))
    }
    
    # Initialize new coordinate columns 
    count_data$x_trans <- rep(0,nrow(count_data))
    count_data$y_trans <- rep(0,nrow(count_data))
    count_data$x_bins_raw <- rep(0,nrow(count_data))
    count_data$y_bins_raw <- rep(0,nrow(count_data))
    count_data$x_bins <- rep(0,nrow(count_data))
    count_data$y_bins <- rep(0,nrow(count_data))
    
    return(list(count_data = count_data, slice_plots = slice_plots))
    
  }

#' Load and parse data, csv
#' 
#' Loads MERFISH data from a csv file, or multiple files in a directory, and combines them into a single data frame. This function was written for "in house" use by Michael Barkasi, and was not intended for general use. You can try it, but it may not work for your data and isn't documented in a user-friendly way.
#' 
#' @param data_path Path to the directory containing the HDF5 files
#' @param remove_L1 Logical, whether to exclude cells in layer 1 (default is TRUE)
#' @param initialize_zeros Logical, whether to initialize new coordinate columns to zero (default is FALSE)
#' @param load_first_file_only Logical, whether to load only the first file found (default is FALSE)
#' @param verbose Logical, whether to print progress messages (default is TRUE)
#' @return A list containing the combined count data and a list of slice plots for each mouse
#' @examples
#' \dontrun{
#' # Not runnable in general: parse_csv() (called internally) recognizes only a
#' # handful of hardcoded file paths from the original data collection, so this
#' # only works on those specific files.
#' md <- make_count_data_csv("path/to/csv/files")
#' str(md$count_data)
#' }
#' @export
make_count_data_csv <- function(
    data_path, 
    remove_L1            = TRUE,
    initialize_zeros     = FALSE,
    load_first_file_only = FALSE,
    verbose              = TRUE
  ) {

    if (!requireNamespace("data.table", quietly = TRUE)) {
      stop("make_count_data_csv() requires the 'data.table' package to read csv files. Install it with install.packages(\"data.table\").")
    }

    # Get a list of all csv files in the "data" folder
    files <- list.files(
      path = data_path, # Defined in the main script
      pattern = "\\.csv$", 
      full.names = TRUE
    )
    files_short <- basename(files)
    names(files) <- paste("mouse", seq_along(files)) # These numbers will correspond to the ran levels assigned latter
    names(files_short) <- names(files)
    if (load_first_file_only) {
      files <- files[1]
      files_short <- files_short[1]
    }
    if (verbose) {
      .snk_report("Loading raw data")
      .snk_horizontal_rule(reps = .snk_simple_break_reps)
      .snk_report_progress(paste("Found", length(files), "files."))
      .snk_print_var_list("File names",files_short)
    }
    
    # Loop through each file and parse it
    slice_plots <- list()
    count_list <- vector("list", length(files))
    cat("Loading and parsing file for mouse number: ")
    for (f in seq_along(files)) {
      if (f < length(files)) cat(f, ", ", sep="") else cat(f, "\n")
      parsed <- parse_csv(file_path = files[f], mouse_num = f, remove_L1 = remove_L1)
      slice_plots[[paste0("slice_plot", f)]] <- parsed$slice_plot
      count_list[[f]] <- parsed$transcript_counts
    }
    
    # Combine data from all mice
    count_data <- do.call(rbind, count_list)
    count_data$hemisphere <- droplevels(count_data$hemisphere)
    count_data$hemisphere <- relevel(count_data$hemisphere, ref = "left")
    count_data$age        <- factor(count_data$age, levels = sort(as.integer(levels(count_data$age))))
    
    # Print summary
    if (verbose) {
      .snk_print_vec("Number of mice", length(files))
      .snk_print_vec("Total transcripts", nrow(count_data))
    }
    
    # Initialize new coordinate columns 
    if (initialize_zeros) {
      count_data$x_trans <- rep(0,nrow(count_data))
      count_data$y_trans <- rep(0,nrow(count_data))
      count_data$x_bins_raw <- rep(0,nrow(count_data))
      count_data$y_bins_raw <- rep(0,nrow(count_data))
      count_data$x_bins <- rep(0,nrow(count_data))
      count_data$y_bins <- rep(0,nrow(count_data))
    }
    
    return(list(count_data = count_data, slice_plots = slice_plots))
    
  }

# Functions to transform into laminar and columnar coordinates #########################################################

# Note: 
#  laminar axis goes to y, with cortical surface in the positive direction (zero is deepest layer, L6)
#  columnar axis goes to x, with anterior in the positive direction (zero is most posterior)

# Helper for thinning points before plotting (internal)
#  Returns the indices of at most max_n of n rows, evenly spaced. Deterministic: it uses no random numbers, so it
#  neither depends on nor changes the caller's random state.
.thin_rows <- function(n, max_n) {
    if (n <= max_n) return(seq_len(n))
    unique(round(seq(1, n, length.out = max_n)))
  }

# Helper for fitting the laminar curve that flattening removes (internal; used by coordinate_transform)
#  Fits y = b0 + b1*x + b2*x^2 to a layer's cells robustly and deterministically: cells are sorted by x (ties by y)
#  and split into equal-count bins; the curve is fitted by weighted least squares to the bins' median x and median
#  y, weighted by cell count. Medians make the fit insensitive to stray cells, and no random numbers are used.
#  Returns c(b0, b1, b2), or NULL if there are too few cells or bins for a fit.
.robust_layer_curve <- function(
    x,                  # x coordinate of each cell in the layer
    y,                  # y coordinate of each cell in the layer
    min_per_bin = 5     # bins with fewer cells than this are left out of the fit
  ) {
    ok <- is.finite(x) & is.finite(y)
    x  <- x[ok]
    y  <- y[ok]
    n  <- length(x)
    if (n < 3 * min_per_bin) return(NULL)
    n_bins <- max(3, min(30, floor(n / 20)))
    o      <- order(x, y)
    bin    <- ceiling(seq_len(n) * n_bins / n)
    med_x  <- vapply(split(x[o], bin), stats::median, numeric(1))
    med_y  <- vapply(split(y[o], bin), stats::median, numeric(1))
    w      <- tabulate(bin, nbins = n_bins)
    keep   <- w >= min_per_bin
    if (sum(keep) < 3) return(NULL)
    X    <- cbind(1, med_x[keep], med_x[keep]^2)
    beta <- stats::lm.wfit(X, med_y[keep], w[keep])$coefficients
    if (any(!is.finite(beta))) return(NULL)
    unname(beta)
  }

# Helper function for plotting
plot_results <- function(
    df, 
    coordinates,         # Set of coordinates to rotate, columns as dimensions, rows as points
    mouse_num,
    plot_title,
    separate_hemi = TRUE
  ) {
   
    # Check if mask has been applied 
    mask <- df$mouse == mouse_num 
    df <- df[mask,]
    if (nrow(df) != nrow(coordinates)) coordinates <- coordinates[mask,]
    
    # Force correct coordinate labels 
    x_coord <- "x_coord"
    y_coord <- "y_coord"
    colnames(coordinates) <- c(x_coord, y_coord)
    range_limit <- range(c(coordinates[, x_coord], coordinates[, y_coord]), na.rm = TRUE)
    
    # Grab masks
    mask_left <- df[,"hemisphere"] == "left"
    mask_right <- df[,"hemisphere"] == "right"
    
    # Get right hemisphere data
    layer_right <- df$layer[mask_right]
    df_right <- coordinates[mask_right,]
    if (separate_hemi) {
      df_right[,x_coord] <- df_right[,x_coord] - min(df_right[,x_coord])
      df_right[,y_coord] <- df_right[,y_coord] - min(df_right[,y_coord])
    }
    df_right <- cbind(df_right, layer_right)
    colnames(df_right)[ncol(df_right)] <- "layer"
    df_right$hemisphere <- "right"
    
    # Get left hemisphere data
    layer_left <- df$layer[mask_left]
    df_left <- coordinates[mask_left,]
    if (separate_hemi) {
      df_left[,x_coord] <- df_left[,x_coord] - min(df_left[,x_coord])
      df_left[,y_coord] <- df_left[,y_coord] - min(df_left[,y_coord])
    }
    df_left <- cbind(df_left, layer_left)
    colnames(df_left)[ncol(df_left)] <- "layer"
    df_left$hemisphere <- "left"
    
    # Combine data
    layers_both <- rbind(df_right, df_left)
    
    # Downsample (deterministically)
    layers_both <- layers_both[.thin_rows(nrow(layers_both), 10000),]
    
    plot <- ggplot(layers_both, aes(x = x_coord, y = y_coord, color = layer)) +
      geom_point(na.rm = TRUE) +
      facet_wrap(~hemisphere) +
      labs(x = "X Coordinate", y = "Y Coordinate", color = "Layer", title = plot_title) +
      theme_minimal()
    
    if (!separate_hemi) {
      plot <- plot + 
        scale_x_continuous(limits = range_limit) + 
        scale_y_continuous(limits = range_limit)
    }
    
    return(plot)
    
  }

# Define helper function for transforming coordinates
coordinate_transform <- function(
    mouse_num, 
    df,
    leveling_layer = "L4",
    nat_left       = FALSE,    # This setting used based on manual visual checks to ensure consistent orientation, causes angle and coordinate sign flips in layer leveling
    nat_right      = FALSE,   # This setting used based on manual visual checks to ensure consistent orientation, causes angle and coordinate sign flips in layer leveling
    verbose        = TRUE
  ) {
    
    if (verbose) .snk_report_progress("Grabbing coordinates and defining layers and hemispheres")
    
    # Grab indexes
    mask        <- df$mouse == mouse_num 
    mask_left   <- df[mask,"hemisphere"] == "left"
    mask_right  <- df[mask,"hemisphere"] == "right"
    
    # Define columns for coordinate
    x_coord     <- "x_coord"
    y_coord     <- "y_coord"
    all_coord   <- c(x_coord, y_coord)
    
    # Grab coordinates 
    coordinates <- df[mask, all_coord]
    
    # Define layer rows
    mask_left_L1   <- mask_left  & df[mask, "layer"] == "L1"
    mask_right_L1  <- mask_right & df[mask, "layer"] == "L1"
    mask_left_L23  <- mask_left  & df[mask, "layer"] == "L23"
    mask_right_L23 <- mask_right & df[mask, "layer"] == "L23"
    mask_left_L4   <- mask_left  & df[mask, "layer"] == "L4"
    mask_right_L4  <- mask_right & df[mask, "layer"] == "L4"
    mask_left_L5   <- mask_left  & df[mask, "layer"] == "L5"
    mask_right_L5  <- mask_right & df[mask, "layer"] == "L5"
    mask_left_L6a  <- mask_left  & df[mask, "layer"] == "L6a"
    mask_right_L6a <- mask_right & df[mask, "layer"] == "L6a"
    mask_left_L6b  <- mask_left  & df[mask, "layer"] == "L6b"
    mask_right_L6b <- mask_right & df[mask, "layer"] == "L6b"
    
    # Put layer rows in convenient lists
    # ... left hemisphere
    layer_rows_left <- list(
      L1  = mask_left_L1,
      L23 = mask_left_L23,
      L4  = mask_left_L4,
      L5  = mask_left_L5,
      L6a = mask_left_L6a,
      L6b = mask_left_L6b
    )
    # ... right hemisphere
    layer_rows_right <- list(
      L1  = mask_right_L1,
      L23 = mask_right_L23,
      L4  = mask_right_L4,
      L5  = mask_right_L5,
      L6a = mask_right_L6a,
      L6b = mask_right_L6b
    )
    
    # Plot original data (this mouse only, thinned deterministically, so the plot depends on no other mouse and on
    # no random numbers)
    df2         <- df[mask, ]
    df2         <- df2[.thin_rows(nrow(df2), 10000), ]
    range_limit <- range(c(df2[, x_coord], df2[, y_coord]), na.rm = TRUE)
    plot_untransformed <- ggplot(df2, aes(x = x_coord, y = y_coord, color = layer)) +
      geom_point(na.rm = TRUE) +
      labs(
        x     = "X Coordinate", 
        y     = "Y Coordinate", 
        color = "Layer", 
        title = paste("Untransformed Cortical layers, mouse", mouse_num)
      ) +
      theme_minimal() +
      scale_x_continuous(limits = range_limit) + 
      scale_y_continuous(limits = range_limit)
    plot_list <- list(plot_untransformed = plot_untransformed)
    
    # Step 1: Center each patch (left and right) around the mean point of L5
    if (verbose) .snk_report_progress("Step 1, centering each patch around the mean point of L5")
    # Helper function for recentering data
      recenter_coordinates <- function(
      coord, 
      mask_hemisphere = NULL, 
      mask_layer = NULL
    ) {
      
      if (is.null(mask_layer)) mask_layer <- TRUE
      if (is.null(mask_hemisphere)) mask_hemisphere <- TRUE
      
      mean_x <- mean(coord[mask_layer, x_coord])
      mean_y <- mean(coord[mask_layer, y_coord])
      
      coord[mask_hemisphere,x_coord] <- coord[mask_hemisphere,x_coord] - mean_x
      coord[mask_hemisphere,y_coord] <- coord[mask_hemisphere,y_coord] - mean_y
      
      return(coord)
      
    }
    # ... perform recentering
    coordinates <- recenter_coordinates(coordinates, mask_right, mask_right_L5)
    coordinates <- recenter_coordinates(coordinates, mask_left,  mask_left_L5)
    
    # Test by plotting (recentered)
    plot_recenter <- plot_results(
      df, coordinates, mouse_num,
      paste("Untransformed cortical layers (recentered), mouse", mouse_num)
    )
    plot_list <- c(plot_list, list(plot_recenter = plot_recenter))
    
    # Helper function for leveling
    level_layer <- function(
      data, 
      hemisphere, 
      mask_hemisphere, 
      mask_layer, 
      flip_right    = TRUE,
      natural_left  = FALSE,
      natural_right = FALSE,
      verbose       = FALSE
    ) {
      # Fit linear model to the mask_layer coordinates to get the angle of the slice
      model <- lm(y_coord ~ x_coord, data = data[mask_layer,])
      # Find slope and angle
      slope <- model$coefficients[x_coord]
      if (slope < 0) {
        angle <- -atan(slope)
        if (natural_left || natural_right) angle <- -angle
      } else {
        angle <-  atan(slope)
      }
      if (verbose) cat("\nangle: ", angle*57.3)
      # Center layer on x axis 
      y_mean               <- mean(data[mask_layer, y_coord])
      new_coord            <- data[mask_hemisphere,]
      colnames(new_coord)  <- colnames(data)
      new_coord[, y_coord] <- new_coord[, y_coord] - y_mean
      # Level by rotating
      new_coord <- matrix_transform(new_coord, angle)
      colnames(new_coord)  <- colnames(data)
      # Undo centering
      new_coord[, y_coord] <- new_coord[, y_coord] + y_mean
      # Flip hemispheres if necessary
      if (hemisphere == "right" && flip_right && !natural_right) new_coord[, y_coord] <- -new_coord[, y_coord]
      if (hemisphere == "right" && flip_right &&  natural_right) new_coord[, x_coord] <- -new_coord[, x_coord]
      if (natural_left) new_coord[, y_coord] <- -new_coord[, y_coord]
      # Return just the transformed hemisphere
      return(new_coord)
    }
    
    # Step 2: Rotate each patch so that L4 aligns with the x-axis and L1 (or L23, if L1 removed) is on top
    if (verbose) .snk_report_progress(paste0("Step 2, rotating each patch so that ", leveling_layer, " aligns with the x-axis with anterior in positive y direction"))
    coordinates[mask_right,] <- level_layer(coordinates, "right", mask_right, layer_rows_right[[leveling_layer]], natural_right = nat_right, verbose = FALSE)
    coordinates[mask_left,]  <- level_layer(coordinates, "left",  mask_left,  layer_rows_left[[leveling_layer]],  natural_left  = nat_left,  verbose = FALSE)
    
    # Test by plotting (L4 leveled)
    plot_leveled <- plot_results(
      df, coordinates, mouse_num,
      paste("Transformed cortical layers (L4 leveled), mouse", mouse_num)
    )
    plot_list <- c(plot_list, list(plot_leveled = plot_leveled))
    
    # Step 3: Model and flatten laminar curve based on L4
    if (verbose) .snk_report_progress("Step 3, modeling and flattening laminar curve based on L4")
    
    # Helper function for flattening data
    #  Fits the layer's curve y = f(x) = b0 + b1*x + b2*x^2 with .robust_layer_curve (deterministic, robust to
    #  stray cells; up to 2.6.6 this was an nls fit to a random half of the layer's cells), then subtracts the curve
    #  from every cell of the hemisphere, relative to its value at a reference point: y <- y - (f(x) - f(x_ref)).
    #  The reference is the curve's vertex, as before, when the vertex lies within the layer's x range; otherwise
    #  (a nearly straight layer) it is the layer's median x, which keeps the shift finite.
    flatten <- function(
      data,
      mask_hemisphere,
      mask_layer
    ) {

      # Fit curve
      beta <- .robust_layer_curve(data[mask_layer, x_coord], data[mask_layer, y_coord])

      # If fitting failed, return the unmodified data
      if (is.null(beta))
        return(data[mask_hemisphere, ])

      # Reference point
      x_layer <- data[mask_layer, x_coord]
      x_ref   <- stats::median(x_layer, na.rm = TRUE)
      if (beta[3] != 0) {
        vertex <- -beta[2] / (2 * beta[3])
        if (is.finite(vertex) && vertex >= min(x_layer, na.rm = TRUE) && vertex <= max(x_layer, na.rm = TRUE)) x_ref <- vertex
      }

      # Flatten this hemisphere
      x <- data[mask_hemisphere, x_coord]
      data[mask_hemisphere, y_coord] <- data[mask_hemisphere, y_coord] - (beta[2] * (x - x_ref) + beta[3] * (x^2 - x_ref^2))

      return(data[mask_hemisphere,])

    }
    
    # Flatten each hemisphere
    coordinates[mask_right,] <- flatten(coordinates, mask_right, mask_right_L4)
    coordinates[mask_left,]  <- flatten(coordinates, mask_left, mask_left_L4)
    
    # Test by plotting (flattened)
    plot_flattened <- plot_results(
      df, coordinates, mouse_num,
      paste("Transformed cortical layers (curve flattened), mouse", mouse_num)
    )
    plot_list <- c(plot_list, list(plot_flattened = plot_flattened))
    
    # Translate so all points are positive 
    coordinates[,x_coord] <- coordinates[,x_coord] - min(coordinates[,x_coord])
    coordinates[,y_coord] <- coordinates[,y_coord] - min(coordinates[,y_coord])
    
    return(list(coord = coordinates, plot_list = plot_list))
    
  }

# Helper function for estimating layer boundaries (internal; used by coordinate_binning)
#  For each name in layer_names, the boundary is the floor of that layer, found separately in the left and right
#  hemispheres and then averaged over them, rounded to a whole bin (R rounds .5 to even). A hemisphere's floor is the
#  boundary_quantile quantile of the layer's y bins (type 1, so always a bin some cell is in); boundary_quantile = 0
#  gives the lowest bin, as up to 2.6.6, and a small positive value keeps one stray cell from moving the boundary.
#  Only cells labelled "left" or "right" count. A hemisphere with no cells of the layer is left out of the average,
#  so a layer present in one hemisphere gets that hemisphere's floor, and a layer present in neither gets NA.
.layer_boundary_bins <- function(
    y_bins,                   # y bin of each cell
    layer,                    # layer label of each cell
    hemisphere,               # hemisphere label of each cell ("left", "right", or anything else, e.g. "notROI", to ignore)
    layer_names,              # layers for which to return a boundary, in order
    boundary_quantile = 0.02  # quantile of a layer's bins taken as its floor, in [0, 0.5)
  ) {

    if (!is.numeric(boundary_quantile) || length(boundary_quantile) != 1 || !is.finite(boundary_quantile) ||
        boundary_quantile < 0 || boundary_quantile >= 0.5) {
      stop("boundary_quantile must be a single number in [0, 0.5)")
    }

    layer      <- as.character(layer)
    hemisphere <- as.character(hemisphere)

    hemisphere_floor <- function(layer_name, hemisphere_name) {
      bins <- y_bins[layer %in% layer_name & hemisphere %in% hemisphere_name]
      bins <- bins[!is.na(bins)]
      if (length(bins) == 0) return(NA_real_)
      if (boundary_quantile == 0) return(as.numeric(min(bins)))
      as.numeric(stats::quantile(bins, probs = boundary_quantile, type = 1, names = FALSE))
    }

    vapply(layer_names, function(layer_name) {
      floors <- c(hemisphere_floor(layer_name, "left"), hemisphere_floor(layer_name, "right"))
      floors <- floors[!is.na(floors)]
      if (length(floors) == 0) NA_real_ else round(mean(floors), 0)
    }, numeric(1), USE.NAMES = FALSE)

  }

# Define helper function for binning coordinates and smoothing edges
coordinate_binning <- function(
    mouse_num,
    total_bins,                    # Number of bins to use when binning data
    layer_names,                   # e.g., c("L1", "L23", "L4", "L5", "L6a", "L6b")
    df,
    L1_removed     = TRUE,         # Exclude transcripts in layer 1?
    leveling_layer = leveling_layer,
    nat_left       = FALSE,        # This setting used based on manual visual checks to ensure consistent orientation, causes angle and coordinate sign flips in layer leveling
    nat_right      = FALSE,        # This setting used based on manual visual checks to ensure consistent orientation, causes angle and coordinate sign flips in layer leveling
    verbose        = TRUE,
    boundary_quantile = 0.02       # quantile of a layer's bins taken as its floor (see .layer_boundary_bins)
  ) {

    # Grab rows for the mouse
    mask <- df$mouse == mouse_num
    mask_left <- mask & df[,"hemisphere"] == "left"
    mask_right <- mask & df[,"hemisphere"] == "right"

    # Apply coordinate transform to those rows
    if (verbose) .snk_report_progress("Performing coordinate transform")
    coord_trans <- coordinate_transform(mouse_num, df, leveling_layer = leveling_layer, nat_left = nat_left, nat_right = nat_right)
    plot_list <- coord_trans$plot_list
    coord_trans <- coord_trans$coord

    # Round transformed coordinates to a fixed precision before binning, so that floating-point differences between
    # machines (last-digit differences from BLAS or the math library) cannot move a cell across a bin edge
    coord_trans[, 1] <- round(coord_trans[, 1], 6)
    coord_trans[, 2] <- round(coord_trans[, 2], 6)
    # ... and the same for the integer bins of the edge smoothing below, which truncate
    stable_int <- function(v) as.integer(trunc(round(v, 6)))

    # Find bin boundaries
    max_x <- max(coord_trans[,1])
    max_y <- max(coord_trans[,2])
    bin_ticks_x <- seq(0, max_x + 1, length.out = total_bins+1)
    bin_ticks_y <- seq(0, max_y + 1, length.out = total_bins+1)
    
    # Bin the transformed coordinates
    if (verbose) .snk_report_progress("Binning transformed coordinates")
    x_bins <- findInterval(coord_trans[, 1], bin_ticks_x)
    y_bins <- findInterval(coord_trans[, 2], bin_ticks_y)
    
    # Add bin numbers to df
    df[mask,"x_bins_raw"] <- x_bins
    df[mask,"y_bins_raw"] <- y_bins
    df[mask,"x_bins"] <- x_bins
    df[mask,"y_bins"] <- y_bins
    
    # Apply nonlinear smoothing to bins 
    if (verbose) .snk_report_progress("Smoothing bin edges with nonlinear transformation")
    stretch_to_fill <- function(
      df_, 
      hemisphere_mask,
      upper,
      layer_names
    ) {
      
      # Grab layer to lead stretch
      if (upper && L1_removed) layer_num <- 2
      else if (upper && !L1_removed) layer_num <- 1
      else layer_num <- length(layer_names)
      
      # Grab index
      mask_ <- hemisphere_mask & as.character(df_$layer) == layer_names[layer_num] 
      
      # Find max/min y point in layer
      # ... For smoothing laminar edges:
      Ly_by_x <- rep(NA,total_bins)
      Ly_by_x_abs <- rep(NA,total_bins)
      # ... For smoothing columnar edges:
      Lx_by_y <- rep(NA,total_bins)
      if (upper) {
        # Max point in column in upper layer
        Ly_by_x_vec <- tapply(X = df_$y_bins_raw[mask_], INDEX = df_$x_bins_raw[mask_], FUN = max, na.rm = TRUE)
        Ly_by_x[as.integer(names(Ly_by_x_vec))] <- Ly_by_x_vec
        # Max point in column
        Ly_by_x_abs_vec <- tapply(X = df_$y_bins_raw[hemisphere_mask], INDEX = df_$x_bins_raw[hemisphere_mask], FUN = max, na.rm = TRUE)
        Ly_by_x_abs[as.integer(names(Ly_by_x_abs_vec))] <- Ly_by_x_abs_vec
        # Max point in layer
        Lx_by_y_vec <- tapply(X = df_$x_bins_raw[hemisphere_mask], INDEX = df_$y_bins_raw[hemisphere_mask], FUN = max, na.rm = TRUE)
        Lx_by_y[as.integer(names(Lx_by_y_vec))] <- Lx_by_y_vec
      } else {
        # Min point in column in lower layer
        Ly_by_x_vec <- tapply(X = df_$y_bins_raw[mask_], INDEX = df_$x_bins_raw[mask_], FUN = min, na.rm = TRUE)
        Ly_by_x[as.integer(names(Ly_by_x_vec))] <- Ly_by_x_vec
        # Min point in column
        Ly_by_x_abs_vec <- tapply(X = df_$y_bins_raw[hemisphere_mask], INDEX = df_$x_bins_raw[hemisphere_mask], FUN = min, na.rm = TRUE)
        Ly_by_x_abs[as.integer(names(Ly_by_x_abs_vec))] <- Ly_by_x_abs_vec
        # Min point in layer
        Lx_by_y_vec <- tapply(X = df_$x_bins_raw[hemisphere_mask], INDEX = df_$y_bins_raw[hemisphere_mask], FUN = min, na.rm = TRUE)
        Lx_by_y[as.integer(names(Lx_by_y_vec))] <- Lx_by_y_vec
      }
      
      # Look for any empty columns 
      idx_empty <- which(is.na(Ly_by_x))
      idx_full <- which(!is.na(Ly_by_x))
      idx_empty_abs <- which(is.na(Ly_by_x_abs))
      idx_full_abs <- which(!is.na(Ly_by_x_abs))
      for (i in idx_empty) {
        if (i == 1) Ly_by_x[i] <- Ly_by_x[idx_full[which.min(idx_full > i)]]
        else Ly_by_x[i] <- Ly_by_x[idx_full[which.min(idx_full < i)]]
      }
      for (i in idx_empty_abs) {
        if (i == 1) Ly_by_x_abs[i] <- Ly_by_x_abs[idx_full_abs[which.min(idx_full_abs > i)]]
        else Ly_by_x_abs[i] <- Ly_by_x_abs[idx_full_abs[which.min(idx_full_abs < i)]]
      }
      
      # Look for any empty layers 
      idx_empty <- which(is.na(Lx_by_y))
      idx_full <- which(!is.na(Lx_by_y))
      for (i in idx_empty) {
        if (i == 1) Lx_by_y[i] <- Lx_by_y[idx_full[which.min(idx_full > i)]]
        else Lx_by_y[i] <- Lx_by_y[idx_full[which.min(idx_full < i)]]
      }
      
      # Check bounds, columns
      if (upper) Ly_by_x[Ly_by_x < Ly_by_x_abs] <- Ly_by_x_abs[Ly_by_x < Ly_by_x_abs]
      else Ly_by_x[Ly_by_x > Ly_by_x_abs] <- Ly_by_x_abs[Ly_by_x > Ly_by_x_abs]
      
      # Preserve edge jitter, columns
      if (upper) Ly_by_x <- Ly_by_x + c(abs(diff(Ly_by_x)),0)/2
      else Ly_by_x <- Ly_by_x - c(abs(diff(Ly_by_x)),0)/2
      
      # Check edge jitter, layers 
      if (upper) Lx_by_y <- Lx_by_y + c(abs(diff(Lx_by_y)),0)/2
      else Lx_by_y <- Lx_by_y - c(abs(diff(Lx_by_y)),0)/2
      
      # Perform smoothing
      if (upper) {
        mask_range <- hemisphere_mask & df_$y_bins_raw > total_bins/2
        mask_range_layer <- hemisphere_mask & df_$x_bins_raw > total_bins/2
        to_ <- c(total_bins/2,total_bins)
      } else {
        mask_range <- hemisphere_mask & df_$y_bins_raw < total_bins/2
        mask_range_layer <- hemisphere_mask & df_$x_bins_raw < total_bins/2
        to_ <- c(1,total_bins/2+1)
      }
      x_groups <- split(seq_len(nrow(df_)), df_$x_bins_raw)
      y_groups <- split(seq_len(nrow(df_)), df_$y_bins_raw)
      for (b in 1:total_bins) {
        # ... columns
        idx_x <- x_groups[[as.character(b)]]
        idx_x <- idx_x[mask_range[idx_x]]  # apply mask
        if (upper) from_ <- c(total_bins/2, Ly_by_x[b]) 
        else from_ <- c(Ly_by_x[b], total_bins/2) 
        weight <- abs(total_bins/2 - df_$y_bins_raw[idx_x]) / 
          abs(total_bins/2 - Ly_by_x[b])
        df_$y_bins[idx_x] <- stable_int(
          df_$y_bins_raw[idx_x] * (1 - weight) +
            weight * scales::rescale(
              df_$y_bins_raw[idx_x], 
              to = to_, 
              from = from_
              )
          )
        # ... layers
        idx_y <- y_groups[[as.character(b)]]
        idx_y <- idx_y[mask_range_layer[idx_y]]  # apply mask
        if (upper) from_ <- c(total_bins/2, Lx_by_y[b])
        else from_ <- c(Lx_by_y[b], total_bins/2)
        weight <- abs(total_bins/2 - df_$x_bins_raw[idx_y]) / 
          abs(total_bins/2 - Lx_by_y[b])
        df_$x_bins[idx_y] <- stable_int(
          df_$x_bins_raw[idx_y] * (1 - weight) +
            weight * scales::rescale(
              df_$x_bins_raw[idx_y], 
              to = to_, 
              from = from_
              )
          )
      }
      
      return(df_)
      
    }
    
    # stretch upper half, left
    df <- stretch_to_fill(df, mask_left, upper = TRUE, layer_names)
    # stretch lower half, left
    df <- stretch_to_fill(df, mask_left, upper = FALSE, layer_names)
    # stretch upper half, right
    df <- stretch_to_fill(df, mask_right, upper = TRUE, layer_names)
    # stretch lower half, right
    df <- stretch_to_fill(df, mask_right, upper = FALSE, layer_names)
    
    # Save transformed coordinates
    df[mask,c("x_trans","y_trans")] <- coord_trans
    
    # Make plot
    plot_nonlinear_smoothing <- plot_results(
      df, df[,c("x_bins","y_bins")], mouse_num,
      paste0("Transformed cortical layers, mouse ", mouse_num)
    )
    plot_list <- c(plot_list, list(plot_nonlinear_smoothing = plot_nonlinear_smoothing))
    
    # Estimate layer boundaries
    if (verbose) .snk_report_progress("Estimating layer boundaries")
    # "layer boundary" will mean the floor of the named layer (a low quantile of its bins), averaged over the two
    # hemispheres; the floor of L6b is zero, by definition.
    mouse_rows <- which(mask)
    layer_boundary_bins <- .layer_boundary_bins(
      y_bins            = df$y_bins[mouse_rows],
      layer             = df$layer[mouse_rows],
      hemisphere        = df$hemisphere[mouse_rows],
      layer_names       = layer_names,
      boundary_quantile = boundary_quantile
    )
    # Set boundary for L6b as zero
    layer_boundary_bins[length(layer_names)] <- 0
    
    return(list(df = df, plot_list = plot_list, layer_boundary_bins = layer_boundary_bins))
    
  }

#' Function to transform coordinates for each mouse and extract layer boundary estimates
#' 
#' This function transforms the raw x,y coordinates of cells into laminar (y) and columnar (x) coordinates, bins the data, and estimates layer boundaries for each mouse in the dataset. It generates plots to visualize the transformation process and can optionally save these plots. This function was written for "in house" use by Michael Barkasi, and was not intended for general use. You can try it, but it may not work for your data and isn't documented in a user-friendly way.
#' 
#' @param count_data A list containing the count data and slice plots for each mouse, as produced by the \code{make_count_data} or \code{make_count_data_csv} functions
#' @param total_bins Number of bins into which to divide the spatial axes, e.g., 100
#' @param keep_plots Logical, whether to keep the generated plots in the output (default is FALSE)
#' @param L1_removed Logical, whether the data in count_data has L1 removed (default is TRUE)
#' @param nat_left Logical, setting used based on manual visual checks to ensure consistent orientation, causes angle and coordinate sign flips in layer leveling (default is FALSE)
#' @param nat_right Logical, setting used based on manual visual checks to ensure consistent orientation, causes angle and coordinate sign flips in layer leveling (default is FALSE)
#' @param leveling_layer Character string, the layer to use when leveling tissue patch in coordinate transformation (default is "L4")
#' @param verbose Logical, whether to print progress messages (default is TRUE)
#' @param boundary_quantile Number in [0, 0.5), the quantile of a layer's laminar bins taken as its floor when estimating layer boundaries (default 0.02). A small positive value keeps a few stray cells from moving a boundary; 0 gives the layer's lowest bin, the definition used up to version 2.6.6.
#' @details The transform is deterministic and done mouse by mouse: a mouse's bins depend only on its own cells, not on the random seed, the order of the mice, or which other mice are in \code{count_data}. Each hemisphere's laminar curve is flattened by a robust fit (medians of equal-count bins of the leveling layer's cells along the columnar axis, fitted with a quadratic) rather than, as up to 2.6.6, an \code{nls} fit to a random half of the layer's cells. Transformed coordinates are rounded to six decimal places before binning, so that last-digit floating-point differences between machines cannot move cells across bin edges. Plots are thinned deterministically, and the function neither uses nor changes the random state.
#' @return A list containing the transformed count data (\code{df}), layer boundary estimates (\code{layer.boundary.bins}), and optionally the generated plots (\code{plots}). \code{layer.boundary.bins} is a matrix with one row per mouse and one column per layer (L1, L23, L4, L5, L6a, L6b). Each entry is the floor of that layer (the \code{boundary_quantile} quantile of its bins on the laminar axis), found separately in the left and right hemispheres and averaged over the two, rounded to a whole bin. A layer present in only one hemisphere takes that hemisphere's floor, and a layer present in neither is \code{NA}. The floor of L6b is 0 by definition.
#' @examples
#' \dontrun{
#' # Not runnable on synthetic data: this expects the specific nested
#' # count_data/slice_plots structure produced by make_count_data() or
#' # make_count_data_csv() from real cortical MERFISH data, with real layer
#' # and hemisphere geometry to align on.
#' md <- make_count_data("path/to/hdf5/files")
#' transformed <- cortical_coordinate_transform(md, total_bins = 100)
#' str(transformed$df)
#' }
#' @export
cortical_coordinate_transform <- function(
    count_data,
    total_bins,
    keep_plots     = FALSE,
    L1_removed     = TRUE,
    nat_left       = FALSE, 
    nat_right      = FALSE,    
    leveling_layer = "L4",
    verbose        = TRUE,
    boundary_quantile = 0.02
  ) {

    if (!requireNamespace("scales", quietly = TRUE)) {
      stop("cortical_coordinate_transform() requires the 'scales' package. Install it with install.packages(\"scales\").")
    }

    # Count_data input should have genes across in columns, not stacked in rows
    
    if (verbose) {
      .snk_report("Transforming raw data into laminar and columnar coordinates")
      .snk_horizontal_rule(reps = .snk_simple_break_reps, end_breaks = 0)
    }
    
    # Extract list and slice plots 
    slice_plots <- count_data$slice_plots
    count_data <- count_data$count_data
    
    # Set layer names
    layer_names <- c("L1", "L23", "L4", "L5", "L6a", "L6b")
    layer_boundary_bins <- array (0, dim = c(length(unique(count_data$mouse)),length(layer_names)))
    rownames(layer_boundary_bins) <- unique(count_data$mouse)
    plots <- list()
    
    # Loop through mice
    for (mouse_num in unique(count_data$mouse)) {
      if (verbose) .snk_report(paste("Mouse number", mouse_num))
      
      # Grab slice plot
      assign(paste0("plot_list_m", mouse_num), list(slice_plot = slice_plots[[paste0("slice_plot", mouse_num)]]))
      
      # Transform and bin coordinates
      count_data <- coordinate_binning(mouse_num, total_bins, layer_names, count_data, L1_removed, leveling_layer, nat_left, nat_right, verbose,
                                       boundary_quantile = boundary_quantile)
      
      # Extract layer boundary estimates and plots 
      layer_boundary_bins[mouse_num,] <- count_data$layer_boundary_bins
      assign(paste0("plot_list_m", mouse_num), c(get(paste0("plot_list_m", mouse_num)), count_data$plot_list))
      count_data <- count_data$df
      
      # Make histogram of cell distribution across cortical axis
      this_data <- count_data[count_data$mouse == mouse_num,]
      this_data <- this_data[.thin_rows(nrow(this_data), 50000),]
      hist_distro_plot <- ggplot(this_data, aes(x=y_bins)) +
        geom_histogram(bins = total_bins, fill = "steelblue", color = "black", na.rm = TRUE) + 
        labs(x = "bin num (cortical axis)", y = "observations per bin", title = "Histograms of Laminar (y-axis) Observation Distribution") +
        theme_minimal()
      assign(paste0("plot_list_m", mouse_num), c(get(paste0("plot_list_m", mouse_num)), list(hist_distro_plot = hist_distro_plot)))
      
      # Save plots
      if (keep_plots) plots <- c(plots, list(get(paste0("plot_list_m", mouse_num))))
      else plots <- NULL
      
      # Combine and print plots of interest
      main_title <- textGrob(paste("Coordinate Transformation, mouse", mouse_num), gp = gpar(fontsize = 20, fontface = "bold"))
      make_plots <- get(paste0("plot_list_m", mouse_num))[c("slice_plot", "plot_nonlinear_smoothing", "hist_distro_plot")]
      make_plots <- do.call(arrangeGrob, c(make_plots, ncol = length(make_plots)))
      make_plots <- arrangeGrob(main_title, make_plots, ncol = 1, heights = c(0.05, 0.95))
      grid.arrange(make_plots)
      
    }
    
    # Check if this is Allen data
    if (!("trscrpt_gene_symb" %in% colnames(count_data))) {
      # ... Allen data formatted differently
      
      # Rearrange count_data columns 
      n <- which(colnames(count_data) == "y_coord") # last column before genes
      m <- which(colnames(count_data) == "x_trans") # first column after genes
      t <- ncol(count_data) # last column
      count_data <- count_data[,c(1:n,m:t,(n+1):(m-1))]
      
      # Make cell_num column on front 
      cell_num <- rownames(count_data)
      count_data <- cbind(cell_num, count_data)
    }
    
    return(
      list(
        df = count_data, 
        layer.boundary.bins = layer_boundary_bins,
        plots = plots
      )
    )
    
  }

# Functions for converting to count_data df for WSPmm modal ############################################################

#' Function to convert to WSPmm format
#' 
#' This function converts a data frame of MERFISH data produced by the \code{cortical_coordinate_transform} function into a count data format suitable for input into the WSPmm model. The function bins the data along a specified dimension (either x or y), collapses along the other dimension, and includes specified genes and fixed effects in the output. The resulting count data frame contains counts for each gene in each cell, along with associated metadata such as bin number, context, mouse identifier, and cell number.
#' 
#' @param df.merfish A data frame of MERFISH data produced by the \code{cortical_coordinate_transform} function
#' @param bin.dim A character string specifying the dimension by which to bin the data; must be either "x_bins" or "y_bins"
#' @param gene.list A character vector of genes to include in the count data, which will form the "species" level of the model
#' @param fixed.effect.names A character vector of column names in \code{df.merfish} to include as fixed effects in the count data
#' @param context A character string specifying the context level for fixed effects; if NULL, will use "context", if not a col name of df.merfish, will rep the value
#' @return A data frame in count data format suitable for input into the WSPmm model
#' @examples
#' # A tiny toy data frame in the wide, one-column-per-gene shape that
#' # cortical_coordinate_transform() would normally produce.
#' toy_merfish <- data.frame(
#'   mouse      = rep(1, 6),
#'   cell_num   = 1:6,
#'   x_bins     = c(1, 1, 2, 2, 3, 3),
#'   geneA      = c(2, 0, 5, 1, 3, 4),
#'   geneB      = c(1, 2, 0, 3, 2, 1),
#'   hemisphere = rep(c("left", "right"), 3)
#' )
#' create_count_data_WSPmm(
#'   toy_merfish,
#'   bin.dim            = "x_bins",
#'   gene.list          = c("geneA", "geneB"),
#'   fixed.effect.names = "hemisphere"
#' )
#' @export
create_count_data_WSPmm <- function(
    df.merfish,                                    # data frame of MERFISH data, produced by cortical_coordinate_transform function
    bin.dim = c("x_bins", "y_bins"),               # dimension by which to bin; must be one of these two; will collapse along the other
    gene.list,                                     # character vector of genes to include in count data, forms the "species" level of the model
    fixed.effect.names, 
    context = NULL                                 # context level for fixed effects; if NULL, will use "context", if not a col name of df.merfish, will rep the value 
  ) { 
    
    # Run checks 
    if (length(bin.dim) != 1 || !(bin.dim %in% c("x_bins","y_bins"))) stop("bin.dim must be one of 'x_bins' or 'y_bins'")
    if (!all(c("mouse", "cell_num", fixed.effect.names) %in% colnames(df.merfish))) stop("df.merfish missing mouse, cell_num, or fixed effect column")
   
    # Make count data column names and find its dimensions 
    num_genes <- length(gene.list)
    num_cells <- nrow(df.merfish)
    if (is.null(context)) context <- "context"
    numrow <- num_cells * num_genes
    
    # Make context column 
    if (context == "context") context_col <- rep("context", numrow)
    else if (context %in% colnames(df.merfish)) context_col <- rep(df.merfish[,context], num_genes)
    else context_col <- rep(context, numrow)
    
    # Pre-allocate as much of the count data as possible
    count_data <- data.frame(
      count    = rep(as.numeric(NA), numrow),
      bin      = rep(df.merfish[,bin.dim], num_genes),
      context  = context_col,
      gene     = rep(gene.list, each = num_cells), 
      mouse    = rep(df.merfish[,"mouse"], num_genes),
      cell_num = rep(df.merfish[,"cell_num"], num_genes)
    )
    colnames(count_data)[3] <- context
    
    # Fill out the fixed-effect columns
    count_data_fe <- data.frame(
      matrix(rep(as.character(NA), numrow * length(fixed.effect.names)), nrow = numrow, ncol = length(fixed.effect.names))
    )
    colnames(count_data_fe) <- fixed.effect.names
    for (fe in fixed.effect.names) {
      count_data_fe[,fe] <- rep(df.merfish[,fe], num_genes)
    }
    
    # Combine into one df 
    count_data <- cbind(count_data, count_data_fe)
    
    # Fill in the count data
    for (i in 1:num_genes) {
      g           <- gene.list[i]
      idx_initial <- (i - 1) * num_cells + 1
      idx_final   <- i * num_cells
      count_data[idx_initial:idx_final, "count"] <- df.merfish[, g]
    }
    
    # return count data as data.frame
    return(count_data)
    
  }

#' Function to convert Allen-formatted MERFISH data to WSPmm format
#'
#' This is the \code{\link{create_count_data_WSPmm}} counterpart for MERFISH data already in Allen Brain Atlas
#' format, i.e. already in long form with one row per gene/cell pair (columns \code{trscrpt_gene_symb},
#' \code{trscrpt_ct}, \code{cluster_id}, \code{mouse}), rather than the wide, one-column-per-gene form that
#' \code{create_count_data_WSPmm} expects. Because the data is already long, no \code{gene.list} argument is
#' needed here: genes are read directly from \code{trscrpt_gene_symb}. An \code{age} fixed effect, if requested
#' via \code{fixed.effect.names}, is always set to \code{"p5x"} for every row, since this function was written
#' for a single age cohort; include \code{"age"} in \code{fixed.effect.names} only when that is the cohort you
#' are working with.
#'
#' @param df.merfish A data frame of Allen-formatted MERFISH data, in long form with one row per gene/cell pair
#' @param bin.dim A character string specifying the dimension by which to bin the data; must be either "x_bins" or "y_bins"
#' @param fixed.effect.names A character vector of column names in \code{df.merfish} to include as fixed effects in the count data
#' @param context A character string specifying the context level for fixed effects; if NULL, will use "context" literally for every row; otherwise must be the name of an existing column in \code{df.merfish}, whose values are used as the context level
#' @return A data frame in count data format suitable for input into the WSPmm model
#' @examples
#' # A tiny toy data frame in the long, one-row-per-gene/cell-pair Allen format.
#' toy_allen <- data.frame(
#'   mouse             = rep(1, 4),
#'   cluster_id        = 1:4,
#'   y_bins            = c(1, 1, 2, 2),
#'   trscrpt_gene_symb = c("geneA", "geneB", "geneA", "geneB"),
#'   trscrpt_ct        = c(3, 1, 4, 2),
#'   hemisphere        = c("left", "right", "left", "right")
#' )
#' create_count_data_WSPmm_allen(
#'   toy_allen,
#'   bin.dim            = "y_bins",
#'   fixed.effect.names = "hemisphere"
#' )
#' @export
create_count_data_WSPmm_allen <- function(
    df.merfish,                                    # data frame of MERFISH data, produced by the above functions
    bin.dim = c("x_bins", "y_bins"),               # dimension by which to bin; must be one of these two; will collapse along the other
    fixed.effect.names,
    context = NULL                                 # context level for fixed effects; if NULL, will use "context"
  ) {

    # Make count data column names and find its dimensions
    if (is.null(context)) context <- "context"
    numrow <- nrow(df.merfish)

    # Make context column
    if (context == "context") context_col <- rep("context", numrow)
    else context_col <- df.merfish[,context]
    
    # Grab data
    count_data <- data.frame(
      count = df.merfish$trscrpt_ct,
      bin = df.merfish[,bin.dim],
      context = context_col,
      gene = df.merfish$trscrpt_gene_symb,
      mouse = df.merfish$mouse,
      cell_num = df.merfish$cluster_id
    )
    colnames(count_data)[3] <- context
    
    # Add age column 
    df.merfish$age <- as.factor("p5x")
    
    # Fill out the fixed-effect columns
    count_data_fe <- data.frame(
      matrix(rep(as.character(NA), numrow * length(fixed.effect.names)), nrow = numrow, ncol = length(fixed.effect.names))
    )
    colnames(count_data_fe) <- fixed.effect.names
    for (fe in fixed.effect.names) {
      count_data_fe[,fe] <- df.merfish[,fe]
    }
    
    # Combine into one df 
    count_data <- cbind(count_data, count_data_fe)
   
    # return data frames and token_counts vector 
    return(count_data)
    
  }

