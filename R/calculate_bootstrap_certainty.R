#' @title Calculate Certainty on Bootstrapped Scores
#' @description Calculates certainty - the percentage of bootstrapped values that match expert scores - on sensitivity and directional effect

#' @param bootstrap_scores output from \code{calculate_sensitivity(bootstrap = TRUE)} or\code{calculate_directional_effect(bootstrap = TRUE)}
#' @param expert_scores output from \code{calculate_sensitivity(bootstrap = FALSE)} to append bootstrap certainty to.

#' @return returns the \code{expert_scores} with a new column called 'Certainty', which includes the percentage of bootstrapped sensitivities that matched the weighted average final sensitivity.
#'
#'@export

calculate_bootstrap_certainty <- function(bootstrap_scores, expert_scores) {
  certainty <- length(which(
    bootstrap_scores == expert_scores
  )) /
    length(bootstrap_scores) #calculate the percentage of scores that equal the expert-derived score

  expert_scores <- c(expert_scores, certainty)
  names(expert_scores) <- c("Expert Score", 'Certainty')
  
  return(expert_scores)
}
