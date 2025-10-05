# 6/25/25 functions.R


# source("libraries.R")
source("files/initial.R")

Distribution <- R6::R6Class("Distribution",
                            active = list(
                              df = function(value) {
                                if (missing(value)) {
                                  data.frame(ps= self$ps, qs = self$qs, index = self$index)
                                  
                                } else {
                                  self$ps <- value$ps
                                  self$qs <- value$qs
                                  self$index <- value$index
                                }        
                              }
                            ),
                            public = list(
                              ps = NULL,
                              qs = NULL,
                              name = NULL,
                              index = NULL,
                              parameters = NULL,
                              initialize = function(...) {
                                self$parameters <- Parameters$new(...)
                                self$ps <- self$parameters$input_keys$ps
                                self$qs <- self$parameters$input_keys$qs
                                self$index <- self$parameters$input_keys$index
                              },
                              print = function(object, ...) {
                                df <- data.frame(ps = self$ps, qs = self$qs)
                                print.data.frame(df)
                              },
                              print_pmf = function(object, ...) {
                                print(self$df)
                                return
                                if ("index" %in% colnames(self$df)) {
                                  df <- self$df %>% dplyr::select(index, ps)
                                }else {
                                  df <- self$df %>% dplyr::select(qs, ps)
                                }
                                row.names(df) <- NULL
                                invisible(
                                  print(df %>% kable(digits=8, col.names=c("", "probs"), align="cr") %>% 
                                          kable_styling(bootstrap_options = c("striped", "condensed"),
                                                        font_size = 12,
                                                        full_width = FALSE,
                                                        position = "left") %>%
                                          row_spec(0, background = "yellow", 
                                                   extra_css = "border-top: 2px solid; border-left: 2px solid; border-right: 2px solid;") %>%
                                          row_spec(1, extra_css = "border-top: 2px solid;") %>%  
                                          row_spec(nrow(df), extra_css = "border-bottom: 2px solid;") %>%
                                          column_spec(column = c(1), border_left = TRUE, border_right = TRUE, width="0.5in") %>%
                                          column_spec(column = 2, border_right = TRUE)
                                  )
                                )    
                                
                              },
                              plot_line = function(ylab = "PMF", xlab = "count", title= self$control_keys[["name"]]) {
                                if ("index" %in% colnames(self$df)) {
                                  df <- self$df %>% dplyr::select(index, ps)
                                  colnames(df) <- c("qs", "ps")
                                } else {
                                  df <- self$df %>% dplyr::select(qs, ps)
                                }
                                
                                ggplot(data = df) +
                                  geom_line(aes(x = qs, y = ps)) +
                                  xlab(xlab) +
                                  ylab(ylab) +
                                  ggtitle(title) +
                                  theme(plot.title = element_text(hjust = 0.5))
                              },
                              prob = function(x) {
                                result <- lapply(x, function(z) {
                                  if (z %in% self$index) {
                                    self$ps[which(self$index == z)]
                                  } else {
                                    0
                                  }
                                  })
                                return (unlist(result))
                              },
                              quantile = function(prob) {
                                result <- c()
                                ignore <- lapply(prob, function(p) {
                                  total <- 0
                                  row <- 1
                                  # while instead of lapply -- can't break out of lapply
                                  while (total < p & row <= length(self$ps)) {
                                    if (is(self, "Pmf")) {
                                      total <- total + self$ps[row]
                                    } else {
                                      total <- self$ps[row]
                                    }
                                    if (total >= p) {
                                      result <<- c(result, self$qs[row])
                                    }
                                    row <- row + 1
                                  }
                                  if (total < p) result <- c(result, NA)
                                })
                                return (result)
                              },
                              credible_interval = function(p = 1) {
                                tail <- (1 - p) / 2
                                ps <- c(tail, 1 - tail)
                                result <- self$quantile(ps)
                                return (result)
                              },
                              mean = function() {
                                return(self$make_pmf()$mean())
                              },
                              mode = function() {
                                return (self$make_pmf()$mode())
                              },
                              var = function() {
                                return (self$make_pmf()$var())
                              },
                              std = function() {
                                return (self$make_pmf()$std())
                              }, 
                              median = function() {
                                return (self$make_cdf()$median())
                              },
                              gt_dist = function(x) {
                                new_pmf <- self$make_pmf()
                                return (new_pmf$gt_dist(x))
                              },
                              lt_dist = function(x) {
                                new_pmf <- self$make_pmf()
                                return (new_pmf$lt_dist(x))
                              },
                              ge_dist = function(x) {
                                new_pmf <- self$make_pmf()
                                return (new_pmf$ge_dist(x))
                              },
                              le_dist = function(x) {
                                new_pmf <- self$make_pmf()
                                return (new_pmf$le_dist(x))
                              },
                              eq_dist = function(x) {
                                new_pmf <- self$make_copy()
                                return (new_pmf$eq_dist)
                              },
                              ne_dist = function(x) {
                                new_pmf <- self$make_copy()
                                return (new_pmf$ne_dist)
                              },
                              prob_ge = function(x) {
                                new_pmf <- self$make_copy()
                                return (sum(new_pmf$ps[new_pmf$qs >= x]))
                              },
                              prob_le = function(x) {
                                new_pmf <- self$make_copy()
                                return (sum(new_pmf$ps[new_pmf$qs <= x]))
                              },
                              prob_gt = function(x) {
                                new_pmf <- self$make_copy()
                                if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                                  return (sum(new_pmf$ps[new_pmf$qs > x$qs]))
                                } else {
                                  return (sum(new_pmf$ps[new_pmf$qs > x]))
                                }
                              },
                              prob_lt = function(x) {
                                new_pmf <- self$make_copy()
                                return (sum(new_pmf$ps[new_pmf$qs < x]))
                              },
                              prob_eq = function(x) {
                                new_pmf <- self$make_copy()
                                return (sum(new_pmf$ps[new_pmf$qs == x]))
                              },
                              prob_ne = function(x) {
                                new_pmf <- self$make_copy()
                                return (sum(new_pmf$ps[new_pmf$qs != x]))
                              },
                              div_dist = function(x) {
                                  # computes the pmf of the ratio of values drawn from self and x
                                  new_pmf <- self$make_copy()
                                  if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                                    qs <- as.vector(outer(self$qs, x$qs, `/`))
                                    ps <- as.vector(outer(self$ps, x$ps, `*`))
                                    pmf_df <- data.frame(qs=qs, ps=ps)
                                    tmp <- pmf_df %>% group_by(qs) %>% arrange(qs) %>% summarize(pss=sum(ps))
                                    
                                    
                                    new_pmf$qs <- tmp$qs
                                    new_pmf$ps <- tmp$pss
                                    return (new_pmf)
                                  } else {
                                    new_pmf$qs <- self / x
                                    return (new_pmf)
                                  }
                                }
                              
                              
                              
                              
                            )
)

Cdf <- R6::R6Class("Cdf",
                   inherit = Distribution,
                   public = list(
                     initialize = function(...) {
                       self$parameters <- Parameters$new(...)
                       len <- length(self$parameters$input_keys$ps)
                       self$ps <- cumsum(self$parameters$input_keys$ps)
                       self$qs <- sort(self$parameters$input_keys$qs)
                       self$index <- self$parameters$input_keys$index
                     },
                     make_pmf = function(normalize=TRUE) {
                       new_pmf <- Pmf$new(qs=self$qs, ps = c(self$ps[1], diff(self$ps)), normalize) 
                       return (new_pmf)
                     },
                     make_copy = function() {
                       new_cdf <- Cdf$new(qs=self$qs, ps=self$ps)
                       return (new_cdf)
                     },
                     normalize = function() {
                       total <- self$ps[length(self$ps)]
                       self$ps <- self$ps / total
                     },
                     pick = function(values) {
                       result <- lapply(values, function(z) {
                         ifelse( z %in% self$index, self$ps[self$qs == z], "Key error")
                       })
                       return (unlist(result))
                     },
                     median = function() {
                       return (self$quantile(0.5))
                     },
                     power = function(n) {
                       new_cdf <- self$make_copy()
                       new_cdf$ps <- self$ps ^ n
                       return (new_cdf)
                     },
                     max_dist = function(n) {
                       return (self$power(n))
                     },
                     min_dist = function(n) {
                       new_cdf <- self$make_copy()
                       new_cdf$ps <- 1 - (1 - self$ps)^n
                       return (new_cdf)                     
                     },
                     complement = function() {
                       new_cdf <- self$make_copy()
                       new_cdf$ps <- 1 - self$ps
                       return (new_cdf)
                     }
                       
                     
                     
                     
                     )
) # end of class Cdf


Pmf <- R6::R6Class("Pmf",
                   inherit = Distribution,
                   public = list(
                     make_copy = function() {
                       new_pmf <- Pmf$new(ps=self$ps, qs = self$qs)
                       new_pmf$ps <- self$ps
                       new_pmf$qs <- self$qs
                       new_pmf$index <- self$index
                       return (new_pmf)
                     },
                     make_pmf = function() {
                       return (self)
                     },
                     make_cdf = function() {
                       copy_pmf <- self$make_copy()
                       copy_pmf$normalize()
                       copy_pmf$index <- copy_pmf$qs
                       sorted_pmf <- copy_pmf$df[order(copy_pmf$index),]
                       cdf <- Cdf$new(ps=cumsum(sorted_pmf$ps), qs = sorted_pmf$qs)
                       cdf$ps <- cumsum(sorted_pmf$ps)
                       return (cdf)
                     },
                     pmf_outer = function(dist, operator) {
                       local <- dist$make_copy()
                       qs <- outer(self$qs, local$qs, operator)
                       ps <- outer(self$ps, local$ps, "*")
                       return (ps * qs)
                     },
                     choice = function(size = 1, p = self$ps) {
                       return (sample(self$qs, size = size, replace = TRUE, prob=p))
                     },
                     normalize = function() {
                       total <- sum(self$ps)
                       self$ps <- self$ps / total
                     },
                     add_dist = function(x) {
                       new_pmf <- Pmf$new(ps = self$ps,  qs = self$qs, index = self$qs + x)
                       return (new_pmf)
                     },
                     sub_dist = function(x) {
                       new_pmf <- Pmf$new(ps = self$ps,  qs = self$qs, index = self$qs - x)
                       return (new_pmf)
                     },
                     mul_dist = function(x) {
                       new_pmf <- Pmf$new(ps = self$ps,  qs = self$qs, index = self$qs * x)
                       return (new_pmf)
                     },
                     mode = function(...) {
                       return (getmode(...))
                     },
                     mean = function() {
                       return (sum(self$ps * self$qs))
                     },
                     var = function() {
                       m <- self$mean()
                       d <- self$qs - m
                       return (sum(d^2 * self$ps))
                     },
                     std = function () {
                       return (sqrt(self$var()))
                     },
                     gt_dist = function (x) {
                       if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                         product <- self$pmf_outer(x, ">")
                         return (sum(product))
                       } else {
                         return (sum(self$ps[self$qs > x]))
                       }
                     },
                     lt_dist = function (x) {
                       if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                         product <- self$pmf_outer(x, "<")
                         return (sum(product))
                       } else {
                         return (sum(self$ps[self$qs < x]))
                       }
                     },
                     ge_dist = function (x) {
                       if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                         product <- self$pmf_outer(x, ">=")
                         return (sum(product))
                       } else {
                         return (sum(self$ps[self$qs >= x]))
                       }
                     },
                     le_dist = function (x) {
                       if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                         product <- self$pmf_outer(x, "<=")
                         return (sum(product))
                       } else {
                         return (sum(self$ps[self$qs <= x]))
                       }
                     },
                     eq_dist = function(x) {
                       if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                         product <- self$pmf_outer(x, "==")
                         return (sum(product))
                       } else {
                         return (sum(self$ps[self$qs == x]))
                       }
                     },
                     ne_dist = function(x) {
                       if (inherits(x, c("Distribution", "Pmf", "Cdf"))) {
                         product <- self$pmf_outer(x, "!=")
                         return (sum(product))
                       } else {
                         return (sum(self$ps[self$qs != x]))
                       }
                     },
                     apply_likelihood = function(likelihood, normalize = TRUE) {
                       new_pmf <- self$make_copy()
                       new_pmf$ps <- new_pmf$ps * likelihood
                       if (normalize) new_pmf$ps <- new_pmf$ps / sum(new_pmf$ps)
                       return (new_pmf)
                     },
                     pad_pmf = function(len, value = 0) {
                       new_pmf <- self$make_copy()
                       row <- rep(value, 3)     # ps, qs, index
                       while (length(new_pmf$ps) < len) {
                         new_pmf$df <- rbind(new_pmf$df, row)
                       }
                       return (new_pmf)
                     },
                     add = function(x, multiplier = 1) {
                       new_pmf <- self$make_copy()
                       if (is(x, "Distribution")) {
                         z <- x$ps
                       } else {
                         z <- x
                       }
                       len <- max(length(self$ps), length(z))
                       total <- lapply(seq(1,len), function(n) {
                         ifelse (n <= length(self$ps), v1 <- self$ps[[n]], v1 <- 0)
                         ifelse (n <= length(z), v2 <- z[[n]], v2 <- 0)
                         ignore <- v1 + multiplier * v2
                       })
                       new_pmf$ps <- unlist(total)
                       new_pmf$qs <- seq(1, len)
                       new_pmf$index <- new_pmf$qs
                       return (new_pmf)
                     },
                     sub = function(x) {
                       new_pmf <- self$make_copy()
                       new_pmf$ps <- new_pmf$ps - x
                       return (new_pmf)
                     },
                     mul = function(x) {
                       new_pmf <- self$make_copy()
                       new_pmf$ps <- new_pmf$ps * x
                       return (new_pmf)
                     },
                     div = function(x) {
                       new_pmf <- self$make_copy()
                       new_pmf$ps <- new_pmf$ps / x
                       return (new_pmf)
                     },
                     max = function() {
                       value <- -Inf
                       ignore <- lapply(self$ps, function(x) if (x > value) value <<- x)
                       return (value)
                     },
                     min = function() {
                       value <- +Inf
                       ignore <- lapply(self$ps, function(x) if (x < value) value <<- x)
                       return (value)
                     },
                     max_prob = function() {
                       max_value <- self$max()
                       location <- which(self$ps == max_value)[1]
                        return (self$qs[location])
                     },
                     min_prob = function(x) {
                       min_value <- self$min()
                       return (which(self$ps == min_value)[1])
                     },
                     max_info = function(prefix="") {
                       max_value <- self$max()[1]
                       location <- self$max_prob()[1]
                       if ("index" %in% names(self)) {
                         x <- self$index[location]
                       } else {
                         x <- self$qs[location]
                       }
                       strng <- paste(prefix, "Max value of", max_value, "at location", location, "where x is", x)
                       return (strng)
                     },
                     prob_win = function(pmf) {
                       # Compute the probability of superiority
                       total <- 0
                       ignore1 <- lapply(1:length(self$ps), function(n1) 
                         ignore2 <- lapply(1:length(pmf$ps), function(n2) 
                           if (self$qs[[n1]] > pmf$qs[[n2]]) total <<- total + self$ps[[n1]] * pmf$ps[[n2]]
                         ))
                       return (total)  
                     },
                     prob_lose = function(pmf) {
                       # Compute the probability of superiority
                       total <- 0
                       ignore1 <- lapply(1:length(self$ps), function(n1) 
                         ignore2 <- lapply(1:length(pmf$ps), function(n2) 
                           if (self$qs[[n1]] < pmf$qs[[n2]]) total <<- total + self$ps[[n1]] * pmf$ps[[n2]]
                         ))
                       return (total)  
                     },
                     prob_tie = function(pmf) {
                       # Compute the probability of superiority
                       total <- 0
                       ignore1 <- lapply(1:length(self$ps), function(n1) 
                         ignore2 <- lapply(1:length(pmf$ps), function(n2) 
                           if (self$qs[[n1]] == pmf$qs[[n2]]) total <<- total + self$ps[[n1]] * pmf$ps[[n2]]
                         ))
                       return (total)  
                     }
                     
                     
                     
                     
                   )
)                                                                                           # end of class Pdf  

# ------------------------------------------------------------------------------------------------------------
# stand alone functions, book functions, and helper function
# ------------------------------------------------------------------------------------------------------------

# substitute for Series idxmax
getmode <- function(v) {
  uniquev <- unique(v)
  return (uniquev[which.max(tabulate(match(v, uniquev)))])
}

# chapter 3
update_dice <- function(pmf, data) {
  hypos <- pmf$qs
  likelihood <- 1 / hypos
  impossible <- data > hypos
  likelihood[impossible] <- 0
  new_pmf <- pmf$apply_likelihood(likelihood)
  return (new_pmf)
}

# chapter 5
quantile <- function(pmf, prob) {
  result <- c()
  for (p in prob) {
    total <- 0
    row <- 1
    # while instead of lapply: can't break out of lapply
    while (total < p & row <= length(pmf$ps)) { 
      total <- total + pmf$ps[row]
      if (total >= p) {
        result <- c(result, pmf$qs[row])
      }
      row <- row + 1
    }
    if (total < p) result <- c(result, NA)
  }
  return (result)
}

# chapter 6
make_die <- function(sides) {      
  outcomes <- seq(1, sides)
  die <- Pmf$new(ps=1/sides, qs=outcomes)
  return (die)
}

# chapter 7
update_binomial <- function(pmf, data) {
  xs <- pmf$qs
  likelihood <- dbinom(data[1], data[2], xs )
  pmf <- pmf$apply_likelihood(likelihood)
  return (pmf)
}

make_mixturex <- function(pmf, pmf_seq) {
  ign <- lapply(unlist(pmf_seq), function(x) {marginal
    x$ps })
  df <- array(unlist(ign), dim=c(101, 2601))
  df <- t(df) * as.vector(pmf)
  total  <- apply(df, MARGIN=2, sum)
  pmf <- Pmf$new(ps=total)
  return (pmf)
}  

make_mixture <- function(pmf, pmf_seq) {
  ign <- lapply(unlist(pmf_seq), function(x) {
    x$ps })
  df <- array(unlist(ign), dim=c(101, 2601))
  df <- t(df) * as.vector(pmf)
  total  <- apply(df, MARGIN=2, sum)
  return (total)
}  




# Chapter 13
make_uniform <- function(qs, name=NULL, ...) {
  # Make a Pmf that represents a uniform distribution."""
  pmf = Pmf$new(1.0, qs, ...)
  if (!is.null(name))
    pmf$name  <- name
  return (pmf)
}
# ----- helper functions -------------------------------------------------------------------------------------
add_dist <- function(...) {
  args <- list(...)
  nargs <- length(args)
  ptemp <- list()
  qtemp <- list()
  index <- list()
  lapply(args, function(pmf) {
    ptemp[[length(ptemp)+1]] <<- pmf$ps
    qtemp[[length(qtemp)+1]] <<- pmf$qs
    index[[length(index)+1]] <<- seq(1, length(pmf$ps))
  })
  # create table/data frame of all combination of row numbers
  df <- data.frame(expand.grid(index))
  dfnames <- colnames(df)
  # step thru args by column extracting ps and qs
  
  lapply(seq(1, length(args)), function(column) {
    col <- df[[column]]
    qcol <- paste("q", column, spe="")
    pcol <- paste("p", column, sep="")
    df <<- cbind(df, qtemp[[column]][col], ptemp[[column]][col])
  })
  colnames(df) <- newnames <- make.names(colnames(df), unique=TRUE)
  
  dfp <- (df[, colnames(df)[seq(nargs+2, by=2, length.out=nargs)]] %>% mutate(ps = reduce(., `*`)))$ps   # note the back ticks
  dfq <- (df[, colnames(df)[seq(nargs+1, by=2, length.out=nargs)]] %>% mutate(qs = reduce(., `+`)))$qs   # note the back ticks
  
  df[['qs']] <- dfq
  df[['ps']] <- dfp
  # plotting of results
  plot_df <- df %>% dplyr::select(qs,ps) %>%
    group_by(qs) %>%
    summarize_all(sum)
  
  retrn <- Pmf$new(ps=plot_df$ps, qs = plot_df$qs)
  return (retrn)
} 

sub_dist <- function(...) {
  args <- list(...)
  nargs <- length(args)
  ptemp <- list()
  qtemp <- list()
  index <- list()
  lapply(args, function(pmf) {
    ptemp[[length(ptemp)+1]] <<- pmf$ps
    qtemp[[length(qtemp)+1]] <<- pmf$qs
    index[[length(index)+1]] <<- seq(1, length(pmf$ps))
  })
  # create table/data frame of all combination of row numbers
  df <- data.frame(expand.grid(index))
  dfnames <- colnames(df)
  # step thru args by column extracting ps and qs
  
  lapply(seq(1, length(args)), function(column) {
    col <- df[[column]]
    qcol <- paste("q", column, spe="")
    pcol <- paste("p", column, sep="")
    df <<- cbind(df, qtemp[[column]][col], ptemp[[column]][col])
  })
  colnames(df) <- newnames <- make.names(colnames(df), unique=TRUE)
  
  dfp <- (df[, colnames(df)[seq(nargs+2, by=2, length.out=nargs)]] %>% mutate(ps = reduce(., `*`)))$ps   # note the back ticks
  dfq <- (df[, colnames(df)[seq(nargs+1, by=2, length.out=nargs)]] %>% mutate(qs = reduce(., `-`)))$qs   # note the back ticks
  
  df[['qs']] <- dfq
  df[['ps']] <- dfp
  # plotting of results
  plot_df <- df %>% dplyr::select(qs,ps) %>%
    group_by(qs) %>%
    summarize_all(sum)
  
  retrn <- Pmf$new(ps=plot_df$ps, qs = plot_df$qs)
  return (retrn)
  
}  

mul_dist <- function(...) {
  args <- list(...)
  nargs <- length(args)
  ptemp <- list()
  qtemp <- list()
  index <- list()
  lapply(args, function(pmf) {
    ptemp[[length(ptemp)+1]] <<- pmf$ps
    qtemp[[length(qtemp)+1]] <<- pmf$qs
    index[[length(index)+1]] <<- seq(1, length(pmf$ps))
  })
  # create table/data frame of all combination of row numbers
  df <- data.frame(expand.grid(index))
  dfnames <- colnames(df)
  # step thru args by column extracting ps and qs
  
  lapply(seq(1, length(args)), function(column) {
    col <- df[[column]]
    qcol <- paste("q", column, spe="")
    pcol <- paste("p", column, sep="")
    df <<- cbind(df, qtemp[[column]][col], ptemp[[column]][col])
  })
  colnames(df) <- newnames <- make.names(colnames(df), unique=TRUE)
  
  dfp <- (df[, colnames(df)[seq(nargs+2, by=2, length.out=nargs)]] %>% mutate(ps = reduce(., `*`)))$ps   # note the back ticks
  dfq <- (df[, colnames(df)[seq(nargs+1, by=2, length.out=nargs)]] %>% mutate(qs = reduce(., `*`)))$qs   # note the back ticks
  
  df[['qs']] <- dfq
  df[['ps']] <- dfp
  # plotting of results
  plot_df <- df %>% dplyr::select(qs,ps) %>%
    group_by(qs) %>%
    summarize_all(sum)
  
  retrn <- Pmf$new(ps=plot_df$ps, qs = plot_df$qs)
  return (retrn)
  
} 

prob_lt <- function(pmf1, pmf2) {
  
}

dist_plot <- function(pmf) {
  ggplot(data = pmf$df) +
    geom_bar(aes(x=qs, y=ps), width = 0.5, stat = "identity") +
    ylab("PMF") +
    xlab("Outcome")
}

display_summary <- function(df) {
  print(df)
  return 
  output <- df %>% kable(format = "html", digits = 4, col.names = c("Actual P(win)", "Posterior mean", "Credible interval")) %>%
    kable_styling(bootstrap_options = c("striped", "condensed"), font_size = 12,
                  full_width=FALSE, position="left") %>%
    row_spec(0, background = "yellow", extra_css = "border-top: 2px solid; border-left: 2px solid; border-right: 2px solid;") %>%                                                       
    row_spec(1, extra_css = "border-top: 2px solid;") %>%
    row_spec(nrow(df), extra_css = "border-bottom: 2px solid;") %>%
    column_spec(column = c(1), border_left = TRUE, border_right = TRUE) %>%
    column_spec(column = 2, border_right = TRUE) %>%
    column_spec(column = 3, border_right = TRUE)
  return 
}


loc <- function(db, row) {
  rows <- lapply(db, function(tbl) {
    tbl$df[tbl$qs == row,]$ps
  })
  return <- unlist(rows)
}
pad_list <- function(pmfs, value = 0) {
  max_len <- max(unlist(lapply(pmfs, function(pmf) length(pmf$ps))))
  return <- invisible(lapply(pmfs, function(pmf) pmf$pad_pmf(max_len, value)))
}


 plot_contour <- function(joint, title='', xlab='', ylab='') {
  # Plot a joint distribution with a contour.
  temp <- joint %>% mutate(Var1 = as.numeric(colnames(joint)), Var2 = as.numeric(row.names(joint)))
  plot_df <<- melt(temp, id=c("Var1", "Var2"))
  
  ggplot(data=plot_df) + geom_contour(aes(x=Var1, 
                                          y=as.numeric(levels(variable))[variable],
                                          z=value)) + 
    xlab(xlab) +
    ylab(ylab) +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5)) 
}

make_joint <- function(pmf1, pmf2) {
  # Compute the outer product of two Pmfs.
  df <- data.frame(pmf1$ps %o% pmf2$ps)
  colnames(df) <- NULL
  row.names(df) <- NULL
  colnames(df) <- pmf1$qs
  row.names(df) <- pmf2$qs
  
  return (df)
}
make_joint2 <- function(pmf1, pmf2) {
  # Compute the outer product of two Pmfs.
  df <- data.frame(pmf1$ps %o% pmf2$ps)
  colnames(df) <- NULL
  row.names(df) <- NULL
  colnames(df) <- pmf2$qs
  row.names(df) <- pmf1$qs
  
  return (t(df))
}

swap_3D_columns <- function(x) {
  lenx <- length(x[,1,1])
  leny <- length(x[1,,1])
  lenz <- length(x[1,1,])
  
  result <- array(rep(0, lenx * leny * lenz), dim =c(lenx, leny, lenz))
  ignore <- lapply(1:lenz, function(k)
    lapply(1:leny, function(j) 
      lapply(1:lenx, function(i) {
        result[j, i, k] <<- x[i, j, k]        
      })))  
  return (result)  
}

# from chapter 11
marginal <- function(joint, axis) {
  # Compute a marginal distribution.
  # ids <- c(row.names(joint), colnames(joint))    
  if (axis != 1) axis=2
  sums <- unlist(apply(joint, axis, function(x) sum(x)))
  return (Pmf$new(ps=sums, qs= as.numeric(names(sums))))
}    

# ------------------------------------------------------------------------------------------------------------
sub_dista <- function(pmf1, pmf2) {
  if (inherits(pmf1, c("Distribution", "Pmf", "Cdf"))) {
    qs <- as.vector(t(outer(pmf1$qs, pmf2$qs, `-`)))
    ps <- as.vector(pmf1$ps %o% pmf2$ps)
    df <- data.frame(qs = qs, ps=ps)
    dfx <- df %>% group_by(qs) %>% summarize(series = sum(ps))
    pmf <- Pmf$new()
    pmf$qs <- dfx$qs
    pmf$ps <- dfx$series
    return (pmf)
    
  }
}

kde_from_sample <- function(sample, qs) {
  #Make a kernel density estimate from a sample.
  kde = density(sample, kernel="gaussian", bw="bcv")
  fun <- approxfun(kde$x, kde$y, na.rm=TRUE)
  ps = fun(qs)
  ps[is.na(ps)] <- 0
  pmf = Pmf$new(ps, qs)
  pmf$normalize()
  return (pmf)
}   

kde_from_pmf <- function(pmf, n=101) {
  # Make a kernel density estimate for a PMF.
  kde <- density(pmf$qs, kernel="gaussian", weights=pmf$ps)
  fun <- approxfun(kde$x, kde$y, na.rm=TRUE)
  qs <- seq(min(pmf$qs), max(pmf$qs), length.out=n)
  ps <- fun(qs)
  pmf = Pmf$new(ps=ps, qs=qs)
  pmf$normalize()
  return (pmf)
}


read_sample_file <- function(filename) {
  # file produced from Python file with np.savetxt("sample_control.txt", sample_control, delimiter=",", fmt="%s") 
  lines <- readLines(filename)
  line2 <- gsub("\\(|\\)", "", lines)
  nbrs <- strsplit(line2, ",")
  result <- matrix(sapply(nbrs, as.numeric), ncol=2, byrow = TRUE)
  head(result)
  return (result)
  
}

make_binomial <- function(n, p) {
  ks <- seq(0, n)
  ps <- dbinom(x=ks, n, p)
  return (Pmf$new(ps=ps, qs=qs))
}

pmf_from_dist <- function(dist, qs, normalize=FALSE) {
  # Make a discrete approximation.
  #
  #  dist: SciPy distribution object
  #  qs: quantities
  #
  #  returns: Pmf
  ps <- dist(qs)
  pmf <- Pmf$new(ps=ps, qs=qs, normalize)
  return (pmf)
  
}
