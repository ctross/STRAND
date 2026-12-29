#' A wrapper function for model.matrix that reports more helpful errors.
#'
#' @param x Model equation.
#' @param d Data object.
#' @param name Name of equation for error message.
#' @return Boolean for error being thrown.
#' @export

model_matrix_strand = function(x, d, name){
    if(is_error(model.matrix(x, d))){
        stop(paste0("It appears that you have included a predictor variable in your regression equation that does not appear as (i.e., exactly match) a named variable in the make_strand_data object. \n Check your equations and data declarations.",
                    " This error occurred in the: ", name, " equation."))
    }else{

    # Reject interaction models if block_regression 
    if(name == "block_regression"){
     has_interaction = function(formula){
                            tt = terms(formula)
                            any(attr(tt, "order") > 1)
                           }

     if(has_interaction(x)){
        stop("Interactions cannot be included in block_regression models.")
     }
    }

    # Reject lme4-style syntax 
     has_bars = function(formula){
       any(c("|", "||") %in% all.names(formula))
      }
     
      if(has_bars(x)){
        stop("STRAND does not support lme4 or brms style random-effect syntax (i.e., please remove any | or ||).")
      }
    
    # If clean, then return the model matrix
        return(model.matrix(x, d))
    }
}

