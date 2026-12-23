#####Step1:import tree#####
library(ape)
library(BioGeoBEARS)
ranoid_phylogeny <- read.tree("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\WG_frog_mcctree.tre")
ranoid_phylogeny[[1]] ##file has 3 trees. tree 1: 1 tip 1 node, no branch lenghts
ranoid_phylogeny[[2]] ##tree2: 460 tips, 459 nodes, branch lengths included
ranoid_phylogeny[[3]] ##tree3: same as tree 1
tree <- ranoid_phylogeny[[2]]
is.ultrametric(tree) ###says false, should be true
tree$edge.length <- tree$edge.length * 100
range(node.depth.edgelength(tree)[1:Ntip(tree)]) ###checks the maximum and minimum distance of species from root to tip in the tree. Turns out, difference is negligible
is.ultrametric(tree, tol = 1e-5) ##tree is effectively ultrametric. tol=tolerance
is.rooted(tree) ##check
plot(tree, cex=0.2) ##cex=character expansion. controls font size to fit 460 species

#####Step2: import the area file#####
area_file <- getranges_from_LagrangePHYLIP("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoids_new_areafile.txt")
class(area_file) ###check - class=tipranges (format of BioGeoBEARS for storing data)
str(area_file)   ##check - stucture= matrix file consisting of a dataframe
dim(area_file@df) ##check - acc. to areafile: 442 species and 4 areas

#####Step3: prune phylogeny using area file#####
area_taxa <- rownames(area_file@df) #extract species names from area file
tree_pruned <- drop.tip(
  tree,
  setdiff(tree$tip.label, area_taxa)
) #retaining only species present in the area file
Ntip(tree_pruned) #check number of tips
all(area_taxa %in% tree_pruned$tip.label) #check- all area-file species are present in the pruned tree
setequal(tree_pruned$tip.label, area_taxa) #check- tree and area file contain exactly the same species
plot(tree_pruned, cex = 0.2)
#save tree
write.tree( 
  tree_pruned,
  "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoid_tree_pruned.tre"
)

####Step4: need to check if the names in the phylogeny and areafile are matching
tree_tips <- tree_pruned$tip.label
range_tips <- rownames(area_file@df)

setdiff(tree_tips, range_tips) ##are there taxa in the tree missing in the range data
setdiff(range_tips, tree_tips) ##are there taxa in the range data missing in the tree

####Step5: import timeslices####
timeslices <- scan("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\timeslices_ranoids.txt") #timeslices represent the time boundaries at which the dispersal matrix changes so dont include 0

#####Step6: set up BioGeoBEARS analysis#####
range_size <- rowSums(area_file@df == "1")
table(range_size)  #maximum range size is 3 for our analysis
max_range_size <- 3

#####Step7: DEC model (non-time-stratified)#####
run_DEC <- define_BioGeoBEARS_run()
#load variables
run_DEC$trfn <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoid_tree_pruned.tre"
run_DEC$geogfn <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoids_new_areafile.txt"
run_DEC$max_range_size <- max_range_size
run_DEC$num_cores_to_use <- 1 #cpu core for computing, standard
run_DEC <- readfiles_BioGeoBEARS_run(run_DEC) 
check_BioGeoBEARS_run(run_DEC) #area*species=884

#####Step8: run DEC model#####
res_DEC <- bears_optim_run(run_DEC)

#####Step9: DEC+J model#####
run_DECJ <- run_DEC
##activate +J
run_DECJ$BioGeoBEARS_model_object@params_table["j", ] #first check the default settings for j
run_DECJ$BioGeoBEARS_model_object@params_table["j","type"] <- "free" #change the default from fixed (dec) to free (dec+j)
run_DECJ$BioGeoBEARS_model_object@params_table["j","init"] <- 0.0001 #small positive starting value, according to biogeobears example script
run_DECJ$BioGeoBEARS_model_object@params_table["j","est"]  <- 0.0001

run_DECJ$BioGeoBEARS_model_object <-
  calc_linked_params_BioGeoBEARS_model_object(
    run_DECJ$BioGeoBEARS_model_object
  ) #update linked parameters
run_DECJ <- fix_BioGeoBEARS_params_minmax(run_DECJ) #adjust parameter bounds
run_DECJ$BioGeoBEARS_model_object@params_table
check_BioGeoBEARS_run(run_DECJ) 
res_DECJ <- bears_optim_run(run_DECJ)

####Step10: import distance matrices for dec+x####
d10m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\dist10M3.txt", header = TRUE, row.names = 1)
)
d20m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\dist20m3.txt", header = TRUE, row.names = 1)
)
d30m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\dist30m3.txt", header = TRUE, row.names = 1)
)
d40m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d40m3.txt", header = TRUE, row.names = 1)
)
d50m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d50m3.txt", header = TRUE, row.names = 1)
)
d60m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d60m3.txt", header = TRUE, row.names = 1)
)
d70m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d70m3.txt", header = TRUE, row.names = 1)
)
d80m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d80m3.txt", header = TRUE, row.names = 1)
)
d90m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d90m3.txt", header = TRUE, row.names = 1)
)
d100m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d100m3.txt", header = TRUE, row.names = 1)
)
d110m3 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d110m3.txt", header = TRUE, row.names = 1)
)

#combining into a list
relative_distance_matrices <- list(
  d10m3,
  d20m3,
  d30m3,
  d40m3,
  d50m3,
  d60m3,
  d70m3,
  d80m3,
  d90m3,
  d100m3,
  d110m3
)
relative_distance_matrices <- lapply(relative_distance_matrices, function(mat) {
  rownames(mat) <- make.names(rownames(mat))
  colnames(mat) <- make.names(colnames(mat))
  
  mat <- mat[c("Af", "WG.SL", "I", "SE"),
             c("Af", "WG.SL", "I", "SE")]
  
  rownames(mat) <- c("A", "B", "C", "D")
  colnames(mat) <- c("A", "B", "C", "D")
  
  mat
})
#####Step12: create BioGeoBEARS distance file#####

dists_file <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\distances_BioGeoBEARS.txt"

for (i in seq_along(relative_distance_matrices)) {
  
  mat <- relative_distance_matrices[[i]]
  
  if (i > 1) {
    cat("\n", file = dists_file, append = TRUE)
  }
  
  cat(paste(colnames(mat), collapse = "\t"), "\n",
      file = dists_file, append = (i > 1), sep = "")
  
  write.table(
    mat,
    file = dists_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE,
    append = TRUE
  )
}

cat("\n", file = dists_file, append = TRUE)

run_DECX <- readfiles_BioGeoBEARS_run(run_DECX)

length(run_DECX$timeperiods)
length(run_DECX$list_of_distances_mats)

#####Step11: DEC+X model#####
run_DECX <- run_DEC
run_DECX$timesfn <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\timeslices_ranoids.txt"
run_DECX$distsfn <- dists_file

run_DECX$BioGeoBEARS_model_object@params_table["x", ] #inspect default settings for x
run_DECX$BioGeoBEARS_model_object@params_table["x","type"] <- "free"
run_DECX$BioGeoBEARS_model_object@params_table["x","init"] <- 0 #keep 0. allow model to estimate the effect of distance on dispersal
run_DECX$BioGeoBEARS_model_object@params_table["x","est"]  <- 0

run_DECX$BioGeoBEARS_model_object <-
  calc_linked_params_BioGeoBEARS_model_object(
    run_DECX$BioGeoBEARS_model_object
  ) #update linked parameters

run_DECX <- fix_BioGeoBEARS_params_minmax(run_DECX) #adjust parameter bounds
run_DECX <- readfiles_BioGeoBEARS_run(run_DECX) #read the time slices and distance matrices

run_DECX <- section_the_tree(
  inputs = run_DECX,
  make_master_table = TRUE,
  plot_pieces = FALSE
)

check_BioGeoBEARS_run(run_DECX)

#####Step12: run DEC+X model#####
res_DECX <- bears_optim_run(run_DECX)

#####Step13: DEC+J+X model#####

run_DECJX <- run_DECX

## activate +J
run_DECJX$BioGeoBEARS_model_object@params_table["j","type"] <- "free"
run_DECJX$BioGeoBEARS_model_object@params_table["j","init"] <- 0.0001
run_DECJX$BioGeoBEARS_model_object@params_table["j","est"] <- 0.0001

run_DECJX$BioGeoBEARS_model_object <-
  calc_linked_params_BioGeoBEARS_model_object(
    run_DECJX$BioGeoBEARS_model_object
  )

run_DECJX <- fix_BioGeoBEARS_params_minmax(run_DECJX)

check_BioGeoBEARS_run(run_DECJX)
####step 14: run dec+j+x####
res_DECJX <- bears_optim_run(run_DECJX)

####Step 15: MDMMs- out of africa####
####DEC####

d10m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d10m4.txt",
             header = TRUE, row.names = 1)
)

d20m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d20m4.txt",
             header = TRUE, row.names = 1)
)

d30m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d30m4.txt",
             header = TRUE, row.names = 1)
)

d40m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d40m4.txt",
             header = TRUE, row.names = 1)
)

d50m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d50m4.txt",
             header = TRUE, row.names = 1)
)

d60m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d60m4.txt",
             header = TRUE, row.names = 1)
)

d70m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d70m4.txt",
             header = TRUE, row.names = 1)
)

d80m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d80m4.txt",
             header = TRUE, row.names = 1)
)

d90m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d90m4.txt",
             header = TRUE, row.names = 1)
)

d100m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d100m4.txt",
             header = TRUE, row.names = 1)
)

d110m4 <- as.matrix(
  read.table("C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\d110m4.txt",
             header = TRUE, row.names = 1)
)

### combining individual timeslices into a list ###
dispersal_matrix_list_africa <- list(
  d10m4,
  d20m4,
  d30m4,
  d40m4,
  d50m4,
  d60m4,
  d70m4,
  d80m4,
  d90m4,
  d100m4,
  d110m4
)

length(dispersal_matrix_list_africa) == length(timeslices)

####Step 16: create the BioGeoBEARS run object ####

library(BioGeoBEARS)

runobj <- define_BioGeoBEARS_run()

## load variables
runobj$trfn <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoid_tree_pruned.tre"
runobj$geogfn <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoids_new_areafile.txt"

## time stratification
runobj$timesfn <- NULL
runobj$times <- timeslices
runobj$distsfn <- NULL
runobj$dispersal_multipliers_fn <- NULL
runobj$dispersal_multipliers_list <- dispersal_matrix_list_africa
runobj$list_of_dispersal_multipliers_mats <- dispersal_matrix_list_africa
runobj$use_timeperiods <- TRUE
runobj$stratified <- TRUE

runobj$num_cores_to_use <- 1
runobj$max_range_size <- 3

## read files and perform checks
runobj <- readfiles_BioGeoBEARS_run(runobj)
check_BioGeoBEARS_run(runobj)

resDEC <- bears_optim_run(runobj) ##run model

#### Step 17: activate +J, out-of-africa ####

runobj$BioGeoBEARS_model_object@params_table["j","type"] <- "free"
runobj$BioGeoBEARS_model_object@params_table["j","init"] <- 0.001
runobj$BioGeoBEARS_model_object@params_table["j","est"]  <- 0.001
runobj$BioGeoBEARS_model_object@params_table["j","min"]  <- 0.000001
runobj$BioGeoBEARS_model_object@params_table["j","max"]  <- 2

runobj$BioGeoBEARS_model_object <-
  calc_linked_params_BioGeoBEARS_model_object(
    runobj$BioGeoBEARS_model_object
  )
runobj <- fix_BioGeoBEARS_params_minmax(runobj)

resDECJ <- bears_optim_run(runobj) ##run model

##### Step 18: out of india matrices preparation #####

input_file <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ooi_dispersal_matrices.txt"

lines <- readLines(input_file)
lines <- lines[nzchar(trimws(lines))]

stopifnot(length(lines) == 55)

relative_dispersal_matrices_OOI <- lapply(
  seq(1, length(lines), by = 5),
  function(i) {
    
    mat <- as.matrix(read.table(
      text = lines[i:(i + 4)],
      header = TRUE,
      row.names = 1,
      check.names = FALSE
    ))
    
    mat <- mat[c("Af", "WG+SL", "I", "SE"),
               c("Af", "WG+SL", "I", "SE")]
    
    rownames(mat) <- c("A", "B", "C", "D")
    colnames(mat) <- c("A", "B", "C", "D")
    
    mat
  }
)


dispersal_file_OOI <- "dispersal_multipliers_OOI.txt"

if (file.exists(dispersal_file_OOI)) {
  file.remove(dispersal_file_OOI)
}

for (i in seq_along(relative_dispersal_matrices_OOI)) {
  
  write.table(
    relative_dispersal_matrices_OOI[[i]],
    file = dispersal_file_OOI,
    sep = "\t",
    quote = FALSE,
    col.names = NA,
    append = i > 1
  )
  
  if (i < length(relative_dispersal_matrices_OOI)) {
    cat("\n", file = dispersal_file_OOI, append = TRUE)
  }
}

file.exists(dispersal_file_OOI)

dispersal_matrix_list_india <- rev(relative_dispersal_matrices_OOI)

length(dispersal_matrix_list_india)
length(dispersal_matrix_list_india) == length(timeslices)

print(dispersal_matrix_list_india[[1]])
print(dispersal_matrix_list_india[[11]])

####Step 19: out-of-india DEC model####
runobj_OOI <- define_BioGeoBEARS_run()

## load variables
runobj_OOI$trfn <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoid_tree_pruned.tre"

runobj_OOI$geogfn <- "C:\\Users\\AARYA\\OneDrive\\Desktop\\IBB\\msc_dissertation\\iisc new analysis\\ranoids_new_areafile.txt"

## time stratification
runobj_OOI$timesfn <- NULL
runobj_OOI$times <- timeslices
runobj_OOI$distsfn <- NULL
runobj_OOI$dispersal_multipliers_fn <- NULL
runobj_OOI$dispersal_multipliers_list <- dispersal_matrix_list_india
runobj_OOI$list_of_dispersal_multipliers_mats <- dispersal_matrix_list_india
runobj_OOI$use_timeperiods <- TRUE
runobj_OOI$stratified <- TRUE

runobj_OOI$num_cores_to_use <- 1
runobj_OOI$max_range_size <- 3

## read files and perform checks
runobj_OOI <- readfiles_BioGeoBEARS_run(runobj_OOI)
check_BioGeoBEARS_run(runobj_OOI)

resDEC_OOI <- bears_optim_run(runobj_OOI)

#### Step 20: activate +J for out of India ####

runobj_OOI$BioGeoBEARS_model_object@params_table["j","type"] <- "free"
runobj_OOI$BioGeoBEARS_model_object@params_table["j","init"] <- 0.001
runobj_OOI$BioGeoBEARS_model_object@params_table["j","est"]  <- 0.001
runobj_OOI$BioGeoBEARS_model_object@params_table["j","min"]  <- 0.000001
runobj_OOI$BioGeoBEARS_model_object@params_table["j","max"]  <- 2

runobj_OOI$BioGeoBEARS_model_object <-
  calc_linked_params_BioGeoBEARS_model_object(
    runobj_OOI$BioGeoBEARS_model_object
  )

runobj_OOI <- fix_BioGeoBEARS_params_minmax(runobj_OOI)

resDECJ_OOI <- bears_optim_run(runobj_OOI)



#####from my analysis, the best supported model is DEC+J+X.
#####Will proceed with this model for biogeographic stochastic mapping

####Step 20: run biogeographic stochastic mapping####
library(BioGeoBEARS)
library(parallel)

cl <- makeCluster(1, type = "PSOCK") ## Creating a parallel socket cluster with 1 worker;multiple workers used to distribute computational tasks in BSM

stochastic_mapping_inputs <- get_inputs_for_stochastic_mapping_from_results_object(
  res = res_DECJX,
  cluster_already_open = cl
) ##inputs

num_maps_to_run <- 50 ##maps to run
BSM_results_list <- vector("list", num_maps_to_run)

##running iterative loop to generate 50 independent stochastic maps
for(i in 1:num_maps_to_run){
  
  stochastic_mapping_inputs$cluster_already_open <- TRUE ##computational cluster already running, prevents creating another function
  
  BSM_results_list[[i]] <- stochastic_map_given_inputs( 
    stochastic_mapping_inputs,##prepared input from dec+j+x
    NULL, ##no additionalarguments
    40000, ##maxtries, maximum attempts for a parameter in bsm
    as.numeric(Sys.time()) + i, ##random seed for each map
    TRUE
  )
  
  cat("Finished map", i, "\n") ##display message after each map is generated
}

####Step21: summarise event counts####
event_counts <- data.frame( ##empty data frame to store event counts
  map = 1:num_maps_to_run,
  founder_j = NA,
  subset_s = NA,
  sympatry_y = NA,
  vicariance_v = NA
)

##counting cladogenetic events
for(i in 1:num_maps_to_run){ 
  
  tab <- table(BSM_results_list[[i]]$clado_event_type)
  
  event_counts$founder_j[i] <- ifelse("founder (j)" %in% names(tab), tab["founder (j)"], 0)
  event_counts$subset_s[i] <- ifelse("subset (s)" %in% names(tab), tab["subset (s)"], 0)
  event_counts$sympatry_y[i] <- ifelse("sympatry (y)" %in% names(tab), tab["sympatry (y)"], 0)
  event_counts$vicariance_v[i] <- ifelse("vicariance (v)" %in% names(tab), tab["vicariance (v)"], 0)
}

##summary (mean and sd) of cladogenetic events
summary_events <- data.frame(
  Event = c("Founder (j)", "Subset (s)", "Sympatry (y)", "Vicariance (v)"),
  Mean = c(
    mean(event_counts$founder_j),
    mean(event_counts$subset_s),
    mean(event_counts$sympatry_y),
    mean(event_counts$vicariance_v)
  ),
  SD = c(
    sd(event_counts$founder_j),
    sd(event_counts$subset_s),
    sd(event_counts$sympatry_y),
    sd(event_counts$vicariance_v)
  )
)

summary_events

## inspect stochastic mapping output of 1st map
names(BSM_results_list[[1]])

BSM_results_list[[1]]$anagenetic_events_txt_below_node

## to store anagenetic events
event_counts$range_expansion <- NA
event_counts$range_contraction <- NA

##count anagenetic events for each map
for(i in 1:num_maps_to_run){
  
  ana_events <- BSM_results_list[[i]]$anagenetic_events_txt_below_node
  
  expansions <- sum(grepl("event_type:d", ana_events))
  contractions <- sum(grepl("event_type:e", ana_events))
  
  event_counts$range_expansion[i] <- expansions
  event_counts$range_contraction[i] <- contractions
}

##summarise all events
summary_events <- data.frame(
  Event = c(
    "Founder (j)",
    "Subset (s)",
    "Sympatry (y)",
    "Vicariance (v)",
    "Range expansion",
    "Range contraction"
  ),
  Mean = c(
    mean(event_counts$founder_j),
    mean(event_counts$subset_s),
    mean(event_counts$sympatry_y),
    mean(event_counts$vicariance_v),
    mean(event_counts$range_expansion),
    mean(event_counts$range_contraction)
  ),
  SD = c(
    sd(event_counts$founder_j),
    sd(event_counts$subset_s),
    sd(event_counts$sympatry_y),
    sd(event_counts$vicariance_v),
    sd(event_counts$range_expansion),
    sd(event_counts$range_contraction)
  )
)

summary_events

stopCluster(cl) ##close psock


####Step 22:source-sink dynamics ####

area_names <- c(
  A = "Af",
  B = "WG+SL",
  C = "I",
  D = "SE"
)

##empty matrix to store source-destination pairs##
areas <- names(area_names)

disp_matrix <- matrix(
  0,
  nrow = length(areas),
  ncol = length(areas),
  dimnames = list(
    FROM = unname(area_names),
    TO = unname(area_names)
  )
)

for(i in 1:num_maps_to_run){
  
  ana_events <- BSM_results_list[[i]]$anagenetic_events_txt_below_node ##extracting anagenetic events
  
  disp_events <- ana_events[grepl("event_type:d", ana_events)] ##only dispersal (range expansion) events retained
  
  for(ev in disp_events){
    
    ##source range before event
    from_area <- sub(".*current_rangetxt:([^,]+).*", "\\1", ev)
    
    ##gained area
    to_area <- sub(".*dispersal_to:([^,]+).*", "\\1", ev)
    
    ## considering only single area source ranges
    if(nchar(from_area) == 1 && to_area %in% areas){
      
      disp_matrix[area_names[from_area], area_names[to_area]] <-
        disp_matrix[area_names[from_area], area_names[to_area]] + 1
    }
  }
}

## mean number of events per map ##
disp_matrix_mean <- disp_matrix / num_maps_to_run
disp_matrix_mean

## percentage of all recorded dispersal events ##
total_disp <- sum(disp_matrix_mean)

disp_percent <- round(
  (disp_matrix_mean / total_disp) * 100,
  1
)

## combined output ##
table_final <- matrix(
  "",
  nrow = nrow(disp_matrix_mean),
  ncol = ncol(disp_matrix_mean),
  dimnames = dimnames(disp_matrix_mean)
)

for(i in 1:nrow(disp_matrix_mean)){
  for(j in 1:ncol(disp_matrix_mean)){
    
    table_final[i,j] <- paste0(
      round(disp_matrix_mean[i,j], 2),
      " (",
      disp_percent[i,j],
      "%)"
    )
  }
}

table_final

###Step 23: bar plot showing dispersal event distribution

originating <- rowSums(disp_matrix_mean)
received <- colSums(disp_matrix_mean)

plot_data <- rbind(
  "Dispersal events originating" = originating,
  "Dispersal events received" = received
)

## Plot

barplot(
  plot_data,
  beside = TRUE,
  names.arg = colnames(disp_matrix_mean),
  ylab = "mean dispersal events per map",
  xlab = "Biogeographic area",
  legend.text = TRUE,
  args.legend = list(
    x = "top",
    inset = c(0, -0.15),
    bty = "n",
    horiz = TRUE,
    xpd = TRUE
  ),
  las = 1
)

####Step 24: plot dispersal through time

all_dispersal_times <- c() ##creating empty vectorto store dispersal events

for(i in 1:num_maps_to_run){ ##again using this loop to extract dispersal events across maps
  
  bsm <- BSM_results_list[[i]]
  
  ana_events <- bsm$anagenetic_events_txt_below_node
  times <- bsm$time_bp
  
  disp_rows <- which(grepl("event_type:d", ana_events))
  
  all_dispersal_times <- c(all_dispersal_times, times[disp_rows])
}

##binning into 10 million year time intervals
bins <- seq(0, 110, by = 10)
x_vals <- bins[-length(bins)]

##counting events in each time interval
counts_global <- as.numeric(table(cut(
  all_dispersal_times,
  breaks = bins,
  include.lowest = TRUE,
  right = FALSE
))) / num_maps_to_run


par(mar = c(6,5,3,2))

plot(
  x_vals,
  counts_global,
  type = "b",
  pch = 16,
  xlab = "Time (Ma)",
  ylab = "Mean dispersal events per map",
  main = "Dispersal through time",
  xaxt = "n",
  xlim = c(110, 0)
)
axis(
  1,
  at = seq(110, 0, by = -10),
  labels = seq(110, 0, by = -10),
  cex.axis = 0.8
)

####Step 25: Now using bsm to reconstruct lineage ranges through time. will count number of lineages to plot lineage-through-space-time curves

library(dplyr)
library(tidyr)
library(ggplot2)

area_names <- c("Af", "WG+SL", "I", "SE") ##area order: 0 = Af, 1 = WG+SL, 2 = I, 3 = SE
states <- res_DECJX$inputs$all_geog_states_list_usually_inferred_from_areas_maxareas ##possible ranges, in the same order as BioGeoBEARS state indices. contains individual areas as well as area combinations
time_points <- seq(0, 110, by = 1) ##creating time points from 0 to 110 million years ago, at 1 million intervals

all_map_counts <- list() ##empty list for storing lineage counts for every map

##creating a nested for loop to iterate through stochastic maps and their branches

for (i in seq_along(BSM_results_list)) { ##identifying the stochastic map being processed
  
  bsm <- BSM_results_list[[i]]
  
  segments <- list() #segmenting the branches according to range change
  seg_count <- 1 ##segment counter
  
  for (r in seq_len(nrow(bsm))) { ##iterating branches within map
    
    older_age <- bsm$time_bp[r] + bsm$edge.length[r] ##calculating branch age
    younger_age <- bsm$time_bp[r]
    
    current_state <- bsm$sampled_states_AT_brbots[r] ##retrieving the state associated with bottom node of the branch
    
    ev_string <- bsm$anagenetic_events_txt_below_node[r] ##retrieving geographic changes occuring along branch
    
    ##if else conditional statement. if branch has anagenetic events, split into segments. or else store as one segment
    events <- if (!is.na(ev_string) && ev_string != "none") {
      strsplit(ev_string, ";")[[1]]
    } else {
      character(0)
    }
    
    if (length(events) > 0) {
      
      event_times <- sapply(events, function(ev) {
        as.numeric(sub(".*abs_event_time:([^,]+).*", "\\1", ev))
      })
      
      new_states <- sapply(events, function(ev) {
        as.numeric(sub(".*new_rangenum_1based:([^,]+).*", "\\1", ev))
      })
      
      ##sorting the events from oldest to youngest
      ord <- order(event_times, decreasing = TRUE)
      event_times <- event_times[ord]
      new_states <- new_states[ord]
      
      current_age <- older_age ##initialising the current age
      ##iterating through events now
      for (j in seq_along(event_times)) {
        
        event_age <- event_times[j]
        
        if (event_age < current_age && event_age > younger_age) { ##check to ensure that event falls within the branch interval of youngest to oldest
          
          segments[[seg_count]] <- data.frame(
            start_age = current_age,
            end_age = event_age,
            state = current_state
          )
          seg_count <- seg_count + 1
          
          current_state <- new_states[j]
          current_age <- event_age
        }
      }
      
      segments[[seg_count]] <- data.frame(
        start_age = current_age,
        end_age = younger_age,
        state = current_state
      )
      seg_count <- seg_count + 1
      
    } else {
      
      segments[[seg_count]] <- data.frame( ##to record the range occupied between the current age and the event
        start_age = older_age,
        end_age = younger_age,
        state = current_state
      )
      seg_count <- seg_count + 1
    }
  }
  
  segments_df <- bind_rows(segments)
  
  ##count lineages occupying each area at each time
  counts <- matrix( ##empty matrix
    0,
    nrow = length(time_points),
    ncol = length(area_names),
    dimnames = list(NULL, area_names)
  )
  
  for (k in seq_len(nrow(segments_df))) { ##now going through every segment
    
    seg <- segments_df[k, ]
    
    active <- which( ##basically time points that this segment is active
      time_points <= seg$start_age &
        (
          time_points > seg$end_age |
            (time_points == 0 & seg$end_age <= 0.001)
        )
    )
    
    state_id <- seg$state ##extract state number for segment
    
    if (is.na(state_id) || state_id < 2 || ##check whether the state is missing or it represents 1, i.e, null range
        state_id > length(states)) next
    
    occupied_areas <- states[[state_id]] ##areas represented by the state
    
    if (length(occupied_areas) == 0 ||
        all(is.na(occupied_areas))) next
    
    for (area in occupied_areas) {
      counts[active, area + 1] <-
        counts[active, area + 1] + 1
    }
  }
  
  all_map_counts[[i]] <- counts
}

##average across stochastic maps
mean_counts <- Reduce("+", all_map_counts) / length(all_map_counts)

plot_df <- as.data.frame(mean_counts)
plot_df$time <- time_points

plot_long <- pivot_longer(
  plot_df,
  cols = all_of(area_names),
  names_to = "Area",
  values_to = "Mean_lineages"
)

##plot
ggplot(plot_long, aes(
  x = time,
  y = Mean_lineages,
  colour = Area
)) +
  geom_line(linewidth = 1) +
  scale_x_reverse(
    limits = c(110, 0),
    breaks = seq(110, 0, by = -10)
  ) +
  labs(
    x = "Time (Ma)",
    y = "Mean number of lineages",
    title = "Lineages through space and time",
    colour = "Area"
  ) +
  theme_classic() +
  theme(
    legend.position = "right"
  )

