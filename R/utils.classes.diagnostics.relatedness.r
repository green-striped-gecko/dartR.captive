setOldClass(c("ggplot", "gg"))
# Slot descriptions for output
slotDescriptions <- NULL
slotDescriptions[["InputDf"]] <- "Original genlight input"
slotDescriptions[["SimOutput"]] <- "Genlight object of simulation output"
slotDescriptions[["MergedDf"]] <- "Final dataframe containing results of relatedness analysis"
slotDescriptions[["corOutList"]] <- "Results of correlation analysis"
slotDescriptions[["corVals"]] <- "Output of correlation results between methods"
slotDescriptions[["plotList"]] <- "List of plots"

corrSlotDescriptions <- NULL
corrSlotDescriptions[["rmsePlot"]] <- "Table of RMSE between pedigree and estimated kinship"
corrSlotDescriptions[["varPlot"]] <- "Table of the variance of estimated kinship"
corrSlotDescriptions[["biasPlot"]] <- "Table of the bias (estimated minus pedigree kinship)"

# Base output class (stores original genlight input)
setClass("OutputS4",
         slots = c(BaseInput = "genlight"))

# Display method for OutputS4
setMethod("show", "OutputS4", function(object){
  cat("//// New Object ////\n")
  for(Names in slotNames(object)){
    cat("  @", Names, "\n", sep="")
  }
})

# Base simulation class
setClass("DartSim",
         slots = c(
           type = "character",
           input_data = "genlight",
           table_input = "character",
           sim_input = "character",
           gen_number = "numeric",
           number_iterations = "numeric",
           founder_freq = "ANY"
         ),
         prototype = list(founder_freq = NULL))

# Generic for simulation method
setGeneric("do_sim", function(object) standardGeneric("do_sim"))


# Method for DartSim
setMethod("do_sim", "DartSim", function(object) {
  ref_table <- gl.sim.WF.table(
    file_var = object@table_input,
    x = object@input_data,
    interactive_vars = FALSE
  )
  
  run.args <- list(
    file_var = object@sim_input,
    ref_table = ref_table,
    x = object@input_data,
    number_iterations = object@number_iterations,
    every_gen = 1,
    interactive_vars = FALSE,
    sample_percent = 100,
    gen_number_phase2 = object@gen_number
  )
  # founders (with their realised inbreeding) are kept as generation_0 by
  # the dartR.sim versions that can store them
  if ("store_founders" %in% names(formals(gl.sim.WF.run))) {
    run.args$store_founders <- TRUE
  }
  # and the pedigree of every individual, sampled or not
  if ("store_pedigree" %in% names(formals(gl.sim.WF.run))) {
    run.args$store_pedigree <- TRUE
  }
  # founders take the supplied base-population frequencies (founder_freq),
  # on a dartR.sim that has the argument
  if (!is.null(object@founder_freq) &&
      "founder_freq" %in% names(formals(gl.sim.WF.run))) {
    run.args$founder_freq <- object@founder_freq
  }
  res_sim <- do.call("gl.sim.WF.run", run.args)
  
  return(res_sim)
})


setClass("finalOutputClass", 
         slots = c(
           "InputDf" = "ANY",
           "SimOutput" = "ANY",
           "MergedDf" = "ANY",
           "corOutList" = "ANY",
           "corVals" = "ANY", 
           "plotList" = "ANY"
         ))

setMethod("show", signature =  "finalOutputClass", 
          definition = function(object){
            nameSlots <- slotNames(object)
            cat("********************\n")
            cat("***   OBJECTS    ***\n")
            cat("********************\n")
            for(i in nameSlots){
              currSlot <- slot(object, i)
              if(is.null(currSlot)){
                cat("  @",i,": NULL","\n", sep = "")
              }else{
                cat("  @",i,": ", slotDescriptions[[i]], "\n", sep = "")
              }
            }
          })





setClass("corOutList", 
         slots = c(
           "rmsePlot" = "ANY", 
           "varPlot" = "ANY",
           "biasPlot" = "ANY"
         ))

setMethod("show", signature =  "corOutList", 
          definition = function(object){
            nameSlots <- slotNames(object)
            for(i in nameSlots){
              currSlot <- slot(object, i)
              if(is.null(currSlot)){
                cat("  @",i,": NULL","\n", sep = "")
              }else{
                cat("  @",i,": ", corrSlotDescriptions[[i]], "\n", sep = "")
              }
            }
          })


printCorVals <- function(corValues){
  
  cat("Number iterations:", length(corValues), "\n")
  for(i in 1:length(corValues)){
    cat("Iteration:", i, "\n")
    cat("Correlation between `related` and:","\n")
    colSelect <- colnames(corValues[[i]])[-which(colnames(corValues[[i]])=="rel")]
    for(j in 1:length(colSelect)){
      colSelect <- colnames(corValues[[i]])[-which(colnames(corValues[[i]])=="rel")]
      cat(colSelect[j],": ", corValues[[i]]["rel", colSelect[j]], "\n", sep = "")
    }
  }
}

setClass("corVals", 
         slots = c(
           "corVals" = "ANY"
         ))

setMethod("show", "corVals", function(object){
  printCorVals(object@corVals)
})

















