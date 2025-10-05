# initialize.R 6/25/25

Parameters <- R6::R6Class("Parameters", list(
  input_keys = list(qs = NA,
                    ps = NA,
                    cum = NA,
                    index = NA,
                    weight = NA,
                    p = NA,
                    prob = NA,
                    x = NA,
                    y = NA),
  control_keys = list(
    "debug" = FALSE,
    "normalize" = TRUE,
    "collapse" = FALSE,
    "name" = ""),
  parameter_list = NA,
  
  initialize = function(...) {
    self$parameter_list <- list(...)
    
    if (length(self$parameter_list) > 0) {
      self$check_for_duplicates()
      
      self$parse_control_parameters()
      self$parse_special_parameters()
      self$parse_named_parameters()
      self$parse_unnamed_parameters()
      
      if (length(self$parameter_List) > 0) {
        print("Unused items on input list")
        print(self$parameter_list)
      }
      
      self$adjust_parameters()
    }
  },      # initialize
  
  adjust_parameters = function() {
    ignore <- lapply(names(self$input_keys), function(key) {
      if (any(is.na(self$input_keys[[key]])) | (length(self$input_keys[[key]]) == 0)) {
        self$input_keys[[key]] <- NULL
      }
    })
    if (length(self$input_keys[["qs"]]) == 1 && length(self$input_keysd[["ps"]]) < 1) {
      # it is possible that the user reversed ps and qs on the input line
      tmp <- self$input_keys[["ps"]]
      self$input_keys[["ps"]] <- self$input_keys[["qs"]]
      self$input_keys[["qs"]] <- tmp
    }
    param_names <- names(self$input_keys)
    if (all(c('qs', 'x') %in% param_names))
      stop("Both 'x' and 'qs' are present in arguments")
    
    if ("x" %in% param_names) 
      if (!("qs" %in% self$input_keys)) {
        self$input_keys <- list_rename(self$input_keys, qs = "x")
        param_names <- names(self$input_keys)
      }
    
    if ("y" %in% param_names) 
      if (!("ps" %in% self$input_keys)) {
        self$input_keys <- list_rename(self$input_keys, ps = "x")
        param_names <- names(self$input_keys)
      }
    
    if ("p" %in% param_names) 
      if (!("ps" %in% self$input_keys)) {
        self$input_keys <- list_rename(self$input_keys, ps = "p")
        param_names <- names(self$input_keys)
      }
    
    if ("prob" %in% param_names) 
      if (!("ps" %in% self$input_keys)) {
        self$input_keys <- list_rename(self$input_keys, ps = "prob")
        param_names <- names(self$input_keys)
      }
    
    # if ps is empty, generate even probabilities based on length of qs
    if (length(self$input_keys[["ps"]]) == 0) {
      len <- length(self$input_keys[["qs"]])
      self$input_keys[["ps"]] <- rep(1/len, len)
    }
    # if qs is character, move to index and replace with sequence
    if (is.character(self$input_keys[["qs"]])) {
      self$input_keys[["index"]] <- self$input_keys[["qs"]]
      self$input_keys[["qs"]] <- seq(1, length(self$input_keys[["index"]]))
    }
    
    # if qs does not exist, create a sequence based on ps
    if (!("qs" %in% names(self$input_keys))) {
      self$input_keys[["qs"]] <- seq(1, length(self$input_keys[["ps"]]))
      param_names <- names(self$input_keys)
    }
    
    if (!("index" %in% names(self$input_keys))) {
      self$input_keys[["index"]] <- self$input_keys[["qs"]]
    }
    
    # if ps is single value, divide and spread over entire column
    if (length(unlist(self$input_keys[["ps"]])) == 1) {
      col_length <- length(self$input_keys[["qs"]])
      self$input_keys[["ps"]] <- unlist(rep(self$input_keys[["ps"]], col_length))
      self$input_keys[["ps"]] <- self$input_keys[["ps"]] / sum(self$input_keys[["ps"]])
    }
    
    if (self$control_keys$normalize) self$normalize()
    # self$make_cum()
    
    return
  },                                                  # adjust parameters
  
  parse_control_parameters = function() {
    key_names <- names(self$control_keys)  
    lapply(key_names, function(key) {
      if (key %in% names(self$parameter_list)) {
        self$control_keys[[key]] <<- self$parameter_list[[key]]
        self$remove_from_parameter_list(key)
      }
    }) 
  },        # parse control parameters
  
  parse_named_parameters = function() {
    key_names <- names(self$input_keys)  
    lapply(key_names, function(key) {
      if (key %in% names(self$parameter_list)) {
        self$input_keys[[key]] <- unlist(self$parameter_list[[key]])
        self$remove_from_parameter_list(key)
      }
    }) 
    
  },
  
  parse_special_parameters = function() {
    lapply(c("seq", "fun"), function(key) {
      if (key %in% names(self$parameter_list))
        switch(key, 
               "seq" = self$parse_sequence_parameter(key),
               "fun" = self$parse_function_parameter(key)
        )
    })
    
    return 
  },                     # parse_special_parameters
  
  parse_unnamed_parameters = function() {
    if (length(self$parameter_list) > 0) {
      key_names <- names(self$input_keys) 
      available_keys <- c()         # eligible keys to populate
      lapply(key_names, function(key) {
        if (length(self$input_keys[[key]]) == 1 && is.na(self$input_keys[[key]])) {
          available_keys <<- c(available_keys, key)
        }
      })
      
      idx <- 1
      lapply(seq(length(self$parameter_list), 1, by=-1), function(n) 
        if (is.character(self$parameter_list[[n]]) && length(self$parameter_list[[n]]) == 1)  {
          # process as sequence
          self$parse_sequence_parameter(n)
        } else {
          self$input_keys[available_keys[idx]] <- list(self$parameter_list[[n]])
          self$parameter_list[[n]] <- NULL
          idx <<- idx + 1
        })
    }
  },
  
  parse_sequence_parameter = function(key) {
    t <- self$parameter_list[[key]]
    if (is.character(t)) t <- as.character(unlist(strsplit(t, "")))
    
    self$remove_from_parameter_list(key)
    tmp <- as.data.frame(t) %>% group_by(t) %>% summarize(ps = n())
    self$input_keys[["ps"]] <- unlist(tmp[, 2])
    if (self$control_keys[["normalize"]] )
      self$input_keys[["ps"]] <- self$normalize()
    
    # if t is character, then store it as index. qs needs to be determined later.
    if (is.character(t)) {
      if (is.na(any(self$input_keys[["index"]]))) {
        self$input_keys[["index"]] <- unlist(tmp[,1])
        self$input_keys[["qs"]] <- seq(1, length(self$input_keys[["ps"]]))
        names(self$input_keys[["index"]]) <- "index"
      }
    } else {
      self$input_keys[["qs"]] <- unlist(tmp[,1])
    }
    
    return()
  },
  
  parse_function_parameter = function(key) {

    function_arg <- trimws(deparse(self$parameter_list[[key]], control = NULL))
    self$remove_from_parameter_list(key)
    
    index <- which(startsWith(function_arg, ".Call("))
    pattern <- "^.Call\\(C_(\\w*), .*$"
    match <- str_match(function_arg[index], regex(pattern))
    density_name <- match[2]
    
    function_params <- formals(density_name)
    
    function_param_list <- list()
    lapply(names(function_params), function(param) {
      if (param %in% names(self$parameter_list)) {
        value <- self$parameter_list[[param]]
        self$remove_from_parameter_list(param)
        function_param_list[[param]] <<- value
      }
    })
    

    prob <- do.call(density_name, function_param_list, quote=TRUE)
    self$input_keys[["ps"]] <- prob
    self$input_keys[["qs"]] <- function_param_list[["x"]] 
    return ()
  },       # parse function parameters
  
  
  check_for_duplicates = function() {
    a <- names(self$parameter_list)
    b <- duplicated(a)
    if (any(b)) {
      dups <- a[which(b)]
      stop(paste0("Duplicated parameters: ", list(dups), ". Stopping"))
    }
  },       # check_for_duplicates
  
  remove_from_parameter_list = function(item) {
    if (is.numeric(item)) {
      index <- item 
      self$parameter_list[[index]] <- NULL
    } else {
      if (item %in% names(self$parameter_list)) {
        index <- which(names(self$parameter_list) == item)
        self$parameter_list[[index]] <- NULL
      }
    }
  },              # remove_from_parameter_list
  
  normalize = function() {
    self$input_keys[["ps"]] <- self$input_keys[["ps"]] / sum(self$input_keys[["ps"]])
  },
  
  make_cum = function() {
    self$input_keys[["cum"]] <- cumsum(unlist(self$input_keys[["ps"]]))
  },
  
  dataframe = function() {
    df <- data.frame(ps = self$input_keys[["ps"]],
                     qs = self$input_keys[["qs"]],
                     cum = self$make_cum(), 
                     index = self$input_keys[["index"]])
    
    colnames(df) <- c("ps", "qs", "cum", "index")
    
    return (df)
  },
  
  name = function() return (self$control_keys[["name"]])
  
))        # R6 Class list; R6Class("parameters")

# ------------------------------------------------------------------------------------------------------------
