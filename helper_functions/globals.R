set.seed(42) # For reproducability
N_WORKERS <- 2
n_print <- 1:20
options(future.globals.maxSize=20*1024*1024^2)

fortify.Seurat <- function(x){
  xy <- as.data.frame(Embeddings(x, reduction = "umap"))
  colnames(xy) <- c("x", "y")
  xy$x <- as.numeric(xy$x)
  xy$y <- as.numeric(xy$y)

  return(cbind(xy, as.data.frame(x@meta.data)))
}

dropoutGene <- function(obj, gene){
  genefiltered <- obj[rownames(obj) != gene, ]
  ncells <- Matrix::colSums(GetAssayData(genefiltered, assay = "RNA") > 0)
  return(genefiltered[,ncells >= 1])
}

ReadCellbender_h5 <- function(filename, use.names = TRUE, unique.features = TRUE){
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("Please install hdf5r to read HDF5 files")
  }
  if (!file.exists(filename)) {
    stop("File not found")
  }
  infile <- hdf5r::H5File$new(filename = filename, mode = "r")
  genomes <- c("matrix")
  output <- list()
  if (hdf5r::existsGroup(infile, "matrix")) {
    if (use.names) {
      feature_slot <- "features/name"
    } else {
      feature_slot <- "features/id"
    }
  } else {
    if (use.names) {
      feature_slot <- "gene_names"
    } else {
      feature_slot <- "genes"
    }
  }
  for (genome in genomes) {
    counts <- infile[[paste0(genome, "/data")]]
    indices <- infile[[paste0(genome, "/indices")]]
    indptr <- infile[[paste0(genome, "/indptr")]]
    shp <- infile[[paste0(genome, "/shape")]]
    features <- infile[[paste0(genome, "/", feature_slot)]][]
    barcodes <- infile[[paste0(genome, "/barcodes")]]
    sparse.mat <- Matrix::sparseMatrix(i = indices[] + 1, p = indptr[], x = as.numeric(x = counts[]), dims = shp[], repr = "T")
    if (unique.features) {
      features <- make.unique(names = features)
    }
    rownames(x = sparse.mat) <- features
    colnames(x = sparse.mat) <- barcodes[]
    sparse.mat <- as.sparse(x = sparse.mat)
    if (infile$exists(name = paste0(genome, "/features"))) {
      types <- infile[[paste0(genome, "/features/feature_type")]][]
      types.unique <- unique(x = types)
      if (length(x = types.unique) > 1) {
        message("Genome ", genome, " has multiple modalities, returning a list of matrices for this genome")
        sparse.mat <- sapply(X = types.unique, FUN = function(x) {
          return(sparse.mat[which(x = types == x), ])
        }, simplify = FALSE, USE.NAMES = TRUE)
      }
    }
    output[[genome]] <- sparse.mat
  }
  infile$close_all()
  if (length(x = output) == 1) {
    return(output[[genome]])
  } else {
    return(output)
  }
}

#' Make a wide DF that has some summary data about the clusters, useful for heatmaps
#'
#' @param obj seurat object to run on, needs to have a $timepoint variable
#' @param marker_genes List of marker genes to include
#' @param include_zeros Include zero expression clusters
#' @param sort_genes Use hclust to sort the order of the genes
#' @param sort_clusters Use hclust to sort the order of the clusters
#' @return Returns Wide dataframe
#' @examples
#'
#'heatmap_df <- make_heatmap_df(meso, marker_genes)
#'
#'
#'heatmap_df <- heatmap_df %>% group_by(gene,cluster) %>% summarise(expression_mean=mean(expression))
#'ggplot(heatmap_df, aes(x = gene, y = cluster, fill = expression_mean)) +
#'        geom_tile(color = "white", size = 0.1) +
#'        scale_fill_distiller(palette = "Blues", direction = 1, trans = "sqrt") +
#'        ggtitle("Expression") +
#'        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
#'        coord_equal() +
#'
make_heatmap_df <- function(obj, marker_genes, include_zeros = FALSE, sort_genes = FALSE, sort_clusters = TRUE) {
  marker_genes <- marker_genes
  obj <- obj
  timepoint_factor <- factor(obj$timepoint)
  timepoint_ordered <- ordered(timepoint_factor, levels = unique(obj$timepoint))
  cell_ident_df <- data.frame(timepoint = timepoint_ordered,
                              cluster = Idents(obj))
  count_table <- table(cell_ident_df$timepoint, cell_ident_df$cluster)
  prop_celltypes <- round(prop.table(count_table, 1) * 100, 1)


  counts_markers <- t(FetchData(object = obj, slot = "data", vars = marker_genes))
  rownames(counts_markers) <- gsub("^rna_","",rownames(counts_markers))

  heatmap_df <- data.frame()
  # Todo: Replace this with an apply
  for (cluster in levels(Idents(obj))) {
    for (time in unique(obj$timepoint)) {
      if (as.data.frame.matrix(count_table)[time, cluster] > 3) {

        cell_expression <- melt(t(counts_markers[, Idents(obj) == cluster & obj$timepoint == time]))
        colnames(cell_expression) <- c("cell", "gene", "expression")
        n_rep <- nrow(cell_expression)
        cell_expression[,'cluster'] <- rep(cluster, n_rep)
        cell_expression[,'time'] <- rep(time, n_rep)
        cell_expression[,'prop'] <- rep(as.data.frame.matrix(prop_celltypes)[time, cluster] + 1, n_rep)



        heatmap_df <- rbind(heatmap_df, cell_expression)
      } else if (include_zeros){
        gene_rep <- length(marker_genes)
        zero_df <- data.frame(cell = rep("NA", gene_rep), gene = marker_genes, expression = rep(0, gene_rep),
                              cluster = rep(cluster, gene_rep), time = rep(time, gene_rep), prop = rep(0, gene_rep))
        heatmap_df <- rbind(heatmap_df, zero_df)
      }
    }
  }


  # Use hclust to sort the genes by complete linkage
  if (sort_genes) {
    expression_summary_wide <- acast(heatmap_df, cluster+time~gene, value.var = "expression")
    hc <- hclust(dist(t(expression_summary_wide)))
    heatmap_df$gene <- ordered(as.factor(heatmap_df$gene), colnames(expression_summary_wide)[hc$order])
  } else {
    #Order by defined order..
    heatmap_df$gene <- ordered(as.factor(heatmap_df$gene), marker_genes)
  }

  if (sort_clusters) {
    # Use hclust to sort the clusters by complete linkage
    expression_summary_wide_cluster <- acast(heatmap_df, gene + time ~ cluster, value.var = "expression", fun.aggregate = mean)
    expression_summary_wide_cluster[is.na(expression_summary_wide_cluster)] <- 0
    hc_cluster <- hclust(dist(t(expression_summary_wide_cluster)))
    heatmap_df$cluster <- ordered(as.factor(heatmap_df$cluster), colnames(expression_summary_wide_cluster)[hc_cluster$order])
  } else {
    heatmap_df$cluster <- ordered(as.factor(heatmap_df$cluster), unique(heatmap_df$cluster))
  }


  heatmap_df$time <- ordered(as.factor(heatmap_df$time), levels = rev(unique(obj$timepoint)))
  return(heatmap_df)
}

#' @param x A sparse matrix from the Matrix package.
#' @param file A filename that ends in ".gz".
#' From: https://slowkow.com/notes/sparse-matrix/#writemmgz
writeMMgz <- function(x, file) {
  mtype <- "real"
  if (is(x, "ngCMatrix")) {
    mtype <- "integer"
  }
  writeLines(
    c(
      sprintf("%%%%MatrixMarket matrix coordinate %s general", mtype),
      sprintf("%s %s %s", x@Dim[1], x@Dim[2], length(x@x))
    ),
    gzfile(file)
  )
  data.table::fwrite(
    x = summary(x),
    file = file,
    append = TRUE,
    sep = " ",
    row.names = FALSE,
    col.names = FALSE
  )
}


jaccard <- function(a, b) {
  intersection <- length(intersect(a, b))
  union <- length(a) + length(b) - intersection
  return (intersection/union)
}




saveTiff <- function(path, image, width = 5, height = 5, dpi = 300, units = "in"){
  if (!file.exists(path)){
    dir.create(dirname(path), showWarnings = FALSE)
  }

  if (Sys.info()["sysname"]=='Darwin'){
    # lzw doesn't work on mac with quartz
    tmp_path <- suppressWarnings(normalizePath(paste0(path, "_tmp.tiff")))
    out_path <- suppressWarnings(normalizePath(path))

    tiff(tmp_path, width = width, height = height, units = units, res = dpi, compression = "lzw", type = "quartz")
    print(image)
    dev.off()
    # requires imagemagick
    Sys.sleep(0.5)
    system(paste0("convert ", tmp_path, " -density ", dpi,  " -resize ", width * dpi, "x", height * dpi, "\\> -compress lzw ", out_path), ignore.stdout = TRUE)

    if (file.exists(out_path)) {
      #Delete file if it exists
      file.remove(tmp_path)
    }

  } else {
    tiff(path, width = width, height = height, units = units, res = dpi, compression = "lzw")
    print(image)
    dev.off()
  }

}



#' Run the common Seurat clustering, PCA, and UMAP
#' Includes the option to harmonize the data to counter batch effects
#'
#' @param dims_umap dimensions to run UMAP
#' @param dims_neighbors How many dims for neighbor finding
#' @param k_param k for finding neighbors
#' @param cluster_res Resolution for clustering
#' @return Seurat object
cluster_pca_umap <- function(obj,
                             dims_umap = 1:15,
                             dims_neighbors = 1:15,
                             k_param = 10,
                             cluster_res = 0.3,
                             umap_neighbors = 30,
                             harmony = TRUE,
                             harmonylambda = 1,
                             harmonysigma = 0.1,
                             harmonytheta = 1,
                             assay = "SCT",
                             algorithm = 1) {
  if ("integrated" %in% names(obj)) {
    Seurat::DefaultAssay(obj) <- "integrated"
  }
  obj <- Seurat::RunPCA(obj, verbose = FALSE)
  if (harmony) {
    obj <- RunHarmony(obj,
                      "orig.ident",
                      assay.use = assay,
                      lambda = harmonylambda,
                      sigma = harmonysigma,
                      theta = harmonytheta )  # Setting theta = 1 is more similar to harmonypy behavior
    obj <- Seurat::RunUMAP(obj,
                           reduction = "harmony",
                           dims = dims_umap,
                           verbose = FALSE,
                           n.neighbors = umap_neighbors)
    obj <- Seurat::FindNeighbors(obj,
                                 reduction = "harmony",
                                 dims = dims_neighbors,
                                 k.param = k_param)
  } else {
    obj <- Seurat::RunUMAP(obj,
                           dims = dims_umap,
                           verbose = FALSE,
                           n.neighbors = umap_neighbors)
    obj <- Seurat::FindNeighbors(obj,
                                 dims = dims_neighbors,
                                 k.param = k_param)
  }
  obj <- Seurat::FindClusters(obj,
                              resolution = cluster_res,
                              algorithm = algorithm)
  if ("integrated" %in% names(obj)) {
    Seurat::DefaultAssay(obj) <- "SCT"
  }
  return(obj)
}
