#' Smoothed direct estimates for mortality rates 
#' 
#' The function \code{smoothDirect} replaces the previous function name \code{fitINLA} (before version 1.0.0).
#'
#' @param data Combined dataset
#' @param Amat Adjacency matrix for the regions
#' @param formula INLA formula. See vignette for example of using customized formula.
#' @param time.model Model for the main temporal trend, can be rw1, rw2, or ar1. ar1 is not implemented for yearly model with period data input. Default to be rw2. For ar1 main effect, a linear slope is also added with time scaled to be between -0.5 to 0.5, i.e., the slope coefficient represents the total change between the first year and the last year in the projection period on the logit scale. 
#' @param st.time.model Temporal component model for the interaction term, can be rw1, rw2, or ar1. ar1 is not implemented for yearly model with period data input. Default to be the same as time.model unless specified otherwise. An rw2 interaction excludes the optional region-specific random slopes.
#' @param year.label string vector of year names
#' @param year_label `r lifecycle::badge("deprecated")` replaced by year.label
#' @param year.range Entire range of the years (inclusive) defined in year.label.
#' @param year_range `r lifecycle::badge("deprecated")` replaced by year.range
#' @param is.yearly Logical indicator for fitting yearly or period model.
#' @param m Number of years in each period.
#' @param type.st type for space-time interaction
#' @param survey.effect logical indicator whether to include a survey iid random effect. If this is set to TRUE, there needs to be a column named 'survey' in the input data frame. In prediction, this random effect term will be set to 0. Notice this survey effect is implemented according to the Merter et al. (2015) model, and differently compared to the smoothCluster() function.
#' @param hyper which hyperpriors to use. Default to be using the PC prior ("pc"). 
#' @param pc.u hyperparameter U for the PC prior on precisions.
#' @param pc.alpha hyperparameter alpha for the PC prior on precisions.
#' @param pc.u.phi hyperparameter U for the PC prior on the mixture probability phi in BYM2 model.
#' @param pc.alpha.phi hyperparameter alpha for the PC prior on the mixture probability phi in BYM2 model.
#' @param pc.u.cor hyperparameter U for the PC prior on the autocorrelation parameter in the AR prior, i.e. Prob(cor > pc.u.cor) = pc.alpha.cor.
#' @param pc.alpha.cor hyperparameter alpha for the PC prior on the autocorrelation parameter in the AR prior.
#' @param pc.st.u hyperparameter U for the PC prior on precisions for the interaction term.
#' @param pc.st.alpha hyperparameter alpha for the PC prior on precisions for the interaction term.
#' @param control.compute list of options to be passed to control.compute() in the inla() function. The default argument saves the internal objects created by INLA for posterior sampling later. If the fitted object is too large in size and there is no need to perform joint posterior sampling from the model (only used in benchmarking), this argument can be set to \code{control.compute = list(config = FALSE)} to reduce the size of the fitted object.
#' @param control.inla list of options to be passed to control.inla() in the inla() function. Default to the "adaptive" integration strategy.
#' @param control.fixed list of options to be passed to control.fixed() in the inla() function.  
#' @param verbose logical indicator to print out detailed inla() intermediate steps.
#' @param geo Deprecated.
#' @param rw Deprecated.
#' @param ar Deprecated.
#' @param options Deprecated.
#' @param pc.st.slope.u Optional positive threshold for IID region-specific random slopes. Together with \code{pc.st.slope.alpha}, specifies \eqn{P(|b_i| > u) = alpha} for the marginal slope prior, as in \code{smoothCluster}. The coefficient is the logit change over the full modeled time span. We calibrate a shared PC precision prior for conditionally zero-mean Gaussian slopes. Both arguments default to \code{NA}, excluding slopes. Slopes require spatial and temporal effects and are always excluded when the effective \code{st.time.model} is \code{"rw2"}, without changing its constraints. For yearly models with period data, we scale annual time from -0.5 to 0.5 and use period averages of this covariate.
#' @param pc.st.slope.alpha Marginal tail probability for the optional random slopes, strictly between 0 and 1. Supply both slope-prior arguments to enable slopes with a supported interaction.
#' @param include.time.unstruct Include the temporal IID effect in projections
#'   (default \code{TRUE}). With \code{FALSE}, we still fit the effect and
#'   exclude it from projections for all observed and future periods.
#' @seealso \code{\link{getDirect}}
#' @import Matrix
#' @importFrom stats dgamma
#' @importFrom Matrix Diagonal 
#' @return List of fitted object
#' @author Zehang Richard Li 
#' @references Li, Z., Hsiao, Y., Godwin, J., Martin, B. D., Wakefield, J., Clark, S. J., & with support from the United Nations Inter-agency Group for Child Mortality Estimation and its technical advisory group. (2019). \emph{Changes in the spatial distribution of the under-five mortality rate: Small-area analysis of 122 DHS surveys in 262 subregions of 35 countries in Africa.} PloS one, 14(1), e0210645.
#' @references Mercer, L. D., Wakefield, J., Pantazis, A., Lutambi, A. M., Masanja, H., & Clark, S. (2015). \emph{Space-time smoothing of complex survey data: small area estimation for child mortality.} The annals of applied statistics, 9(4), 1889.
#' @examples
#' \dontrun{
#'   years <- levels(DemoData[[1]]$time)
#'   # obtain direct estimates
#'   data_multi <- getDirectList(births = DemoData, years = years,
#'   regionVar = "region",  timeVar = "time", clusterVar = "~clustid+id",
#'   ageVar = "age", weightsVar = "weights", geo.recode = NULL)
#'   data <- aggregateSurvey(data_multi)
#'   
#'   #  national model
#'   years.all <- c(years, "15-19")
#'   fit1 <- smoothDirect(data = data, Amat = NULL, 
#'   year.label = years.all, year.range = c(1985, 2019), 
#'   time.model = 'rw2', m = 5, control.compute = list(config =TRUE))
#'   out1 <- getSmoothed(fit1)
#'   plot(out1)
#'   
#'   #  subnational model
#'   fit2 <- smoothDirect(data = data, Amat = DemoMap$Amat, 
#'   year.label = years.all, year.range = c(1985, 2019), 
#'   time.model = 'rw2', m = 5, type.st = 4)
#'   out2 <- getSmoothed(fit2)
#'   plot(out2)
#'   
#'   #  subnational space-only model for one period
#'   fit3 <- smoothDirect(data = subset(data, years == "10-14"), 
#'            time.model = NULL, Amat = DemoMap$Amat)
#'   out3 <- getSmoothed(fit3)
#'   plot(out3, plot.CI = TRUE)
#' }
#' @export
smoothDirect <- function(data, Amat, formula = NULL, time.model = c("rw1", "rw2", "ar1")[2], st.time.model = NULL, year.label, year_label = deprecated(), year.range = c(1980, 2014), year_range = deprecated(), is.yearly=TRUE, m = 5, type.st = 1, survey.effect = FALSE, hyper = c("pc", "gamma")[1], pc.u = 1, pc.alpha = 0.01, pc.u.phi = 0.5, pc.alpha.phi = 2/3, pc.u.cor = 0.7, pc.alpha.cor = 0.9, pc.st.u = NA, pc.st.alpha = NA, control.compute = list(dic = TRUE, mlik = TRUE, cpo = TRUE, openmp.strategy = 'default', config = TRUE), control.inla = list(strategy = "adaptive", int.strategy = "auto"), control.fixed = list(), verbose = FALSE, geo = NULL, rw = NULL, ar = NULL, options = NULL, pc.st.slope.u = NA, pc.st.slope.alpha = NA, include.time.unstruct = TRUE){



  if (lifecycle::is_present(year_label)) {
      lifecycle::deprecate_soft("2.0.0", "smoothDirect(year_label)", "smoothDirect(year.label)")
      year.label <- year_label
  }
  if (lifecycle::is_present(year_range)) {
      lifecycle::deprecate_soft("2.0.0", "smoothDirect(year_range)", "smoothDirect(year.range)")
      year.range <- year_range
  }


  if(!is.null(geo)){
    message("Argument geo is deprecated in the smoothDirect function. Only Amat is needed.")
  }
  X <- NULL
  #   message("Covariates in smooth direct estimation is not supported.")

  if(!is.null(options)){
    control.compute = options
    message("The options argument in previous versions is replaced with control.compute argument.")
  }
  msg <- NULL
  # define whether there is the temporal component
  is.temporal <- TRUE
  # Backward compatibility
  if(!is.null(rw) || !is.null(ar)){
    if(is.null(ar)) ar <- 0
    if(is.null(rw)) rw <- 2
    st.rw <- rw
    st.ar <- ar    
    is.ar <- ar > 0 
    is.main.ar <- rw == 0
    # if(is.ar) message("ar > 0: using the AR(p) process for the space-time interaction component.")
    if(rw %in% c(0, 1, 2) == FALSE) stop("Random walk only support rw = 1 or 2.")
    # if(rw == 0) message("rw = 0: using the AR(p) process for the main temporal trend component.")
    time.model <- paste0("rw", rw)
    if(is.main.ar) time.model <- paste0("ar", ar)
    st.time.model <- paste0("rw", st.rw)
    if(is.ar) st.time.model <- paste0("ar", ar)  
    message(paste0("Argument 'rw' and 'ar' have been deprecated in version 1.0.0. They still work as intended for now. In the future, use time.model and st.time.model to specify temporal components\n e.g., time.model = '", time.model, "', st.time.model = '", st.time.model, "'"))

  # New time mode definition...    
  }else{

    if(any(is.null(st.time.model)) || any(is.na(st.time.model))){
      st.time.model <- time.model
    }

    if(any(is.na(time.model)) || any(is.null(time.model))){
      time.model <- NULL
    }    
    if(!is.null(time.model)){
      time.model <- tolower(time.model)
    }else{
      is.temporal <- FALSE
      strata.time.effect <- FALSE
      year.label <- NULL
      is.yearly <- FALSE
    }
    st.time.model <- tolower(st.time.model)

    is.main.ar = FALSE
    is.ar  = FALSE
    ar = 0
    st.ar = 0

    # main effect
    if(is.temporal){
      if(time.model == "rw1"){
        rw = 1
      }else if(time.model == "rw2"){
        rw = 2
      }else if(time.model == "ar1"){ # for future: allow AR(p) here
        rw = 1 # replaced later
        ar = 1
        is.main.ar = TRUE
      }else{
        stop("Temporal main effect only support rw1, rw2, and ar1.")
      }
    }else{
      rw = 0
      ar = 0
    }

    # interaction effect
    if(!is.temporal){
      st.rw = 0
    }else{
      if(st.time.model == "rw1"){
        st.rw = 1
      }else if(st.time.model == "rw2"){
        st.rw = 2
      }else if(st.time.model == "ar1"){ # for future: allow AR(p) here
        st.rw = NULL
        st.ar = 1
        is.ar = TRUE
      }else{
        stop("Temporal interaction effect only support rw1, rw2, and ar1.")
      }
    }
  }

  if(!is.temporal){
    message("----------------------------------",
          "\nSmoothed Direct Model",
            "\n  No temporal components", appendLF = FALSE)
    msg <- paste0(msg,  "\nSmoothed Direct Model",
            "\n  No temporal components")

  }else{
    T <- year.range[2] - year.range[1] + 1
    if(!is.yearly){
      T <- length(year.label)
    }
    message("----------------------------------",
          "\nSmoothed Direct Model",
            "\n  Main temporal model:        ", time.model, 
            "\n  Number of time periods:     ", T, 
            appendLF = FALSE)
    msg <- paste0(msg, "\nSmoothed Direct Model", 
            "\n  Main temporal model:        ", time.model, 
            "\n  Number of time periods:     ", T)
    if(m == 1){
      if(is.yearly){
        message("\n  Temporal resolution:        period model (m = 1)", appendLF=FALSE)
        msg <- paste0(msg, "\n  Temporal resolution:        period model (m = 1)")
      }
      is.yearly = FALSE
    }else if(is.yearly){
      message(paste0("\n  Temporal resolution:        yearly model (m = ", m, ")"), appendLF=FALSE)
      msg <- paste0(msg, "\n  Temporal resolution:        yearly model (m = ", m, ")")
    }else{
      message("\n  Temporal resolution:        period model (m = 1)", appendLF=FALSE)
      msg <- paste0(msg, "\n  Temporal resolution:        period model (m = 1)")
    }
  }
    
    
  if(is.ar && hyper=="gamma"){
    stop("ar1 model only implemented with PC priors for now.")
  }

  if(is.yearly && is.main.ar){
    stop("ar1 effects are not implemented with is.yearly = TRUE. Consider using rw1 or rw2")
  }


  # check region names in Amat is consistent
  if(!is.null(Amat)){
    if(is.null(rownames(Amat))){
        stop("Row names of Amat needs to be specified to region names.")
    }
    if(is.null(colnames(Amat))){
        stop("Column names of Amat needs to be specified to region names.")
    }
    if(sum(rownames(Amat) != colnames(Amat)) > 0){
        stop("Row and column names of Amat needs to be the same.")
    }
    is.spatial <- TRUE
    if(sum(!data$region %in% c("All", colnames(Amat))) > 0){
        stop("Exist regions in the data frame but not in Amat.")
    }
  }else{
    is.spatial <- FALSE
    is.ar <- FALSE
  }

  has.st.slope <- !(length(pc.st.slope.u) == 1L && is.na(pc.st.slope.u) &&
                    length(pc.st.slope.alpha) == 1L && is.na(pc.st.slope.alpha))
  if(has.st.slope){
    if(!is.spatial || !is.temporal){
      stop("Region-specific slopes require spatial and temporal effects.")
    }
    if(st.time.model == "rw2"){
      message("Region-specific slopes excluded for an rw2 interaction.")
      has.st.slope <- FALSE
    }else if(!is.numeric(pc.st.slope.u) || length(pc.st.slope.u) != 1L ||
             !is.finite(pc.st.slope.u) || pc.st.slope.u <= 0 ||
             !is.numeric(pc.st.slope.alpha) || length(pc.st.slope.alpha) != 1L ||
             !is.finite(pc.st.slope.alpha) || pc.st.slope.alpha <= 0 ||
             pc.st.slope.alpha >= 1){
      stop("Supply both pc.st.slope.u > 0 and 0 < pc.st.slope.alpha < 1 as finite numbers.")
    }
  }

  if(is.spatial){ 
    message("\n  Spatial effect:             bym2",
            "\n  Number of regions:          ", dim(Amat)[1], 
             appendLF=FALSE) 
    msg <- paste0(msg, "\n  Spatial effect:             bym2",
            "\n  Number of regions:          ", dim(Amat)[1])
  }
  if(is.spatial && is.temporal){
    message("\n  Interaction temporal model: ", st.time.model, 
            "\n  Interaction type:           ", type.st, appendLF=FALSE)
    msg <- paste0(msg, "\n  Interaction temporal model: ", st.time.model, 
            "\n  Interaction type:           ", type.st)
  }
  msg <- paste0(msg, "\n")
  message("\n----------------------------------")


  # get around CRAN check of using un-exported INLA functions
  rate0 <- shape0 <- my.cache <- inla.as.sparse <- type <- NULL

  if (!isTRUE(requireNamespace("INLA", quietly = TRUE))) {
    stop("You need to install the packages 'INLA'. Please run in your R terminal:\n  install.packages('INLA', repos=c(getOption('repos'), INLA='https://inla.r-inla-download.org/R/stable'), dep=TRUE)")
  }
  if (!is.element("Matrix", (.packages()))) {
    attachNamespace("Matrix")
  }
  # If INLA is installed, then attach the Namespace (so that all the relevant functions are available)
  if (isTRUE(requireNamespace("INLA", quietly = TRUE))) {
    if (!is.element("INLA", (.packages()))) {
      attachNamespace("INLA")
    }


    tau = exp(10)

   
    
    ## ---------------------------------------------------------
    ## Common Setup
    ## --------------------------------------------------------- 
    if(!is.spatial){
      data <- data[which(data$region == "All"), ]
      if(length(data) == 0){
        stop("Spatial adjacency matrix is not provided and no observation labeled 'All' either.")
      }
    } else{
      data <- data[which(data$region != "All"), ]
    }  


    ####  Re-calculate hyper-priors (for gamma only)     
    priors <- simhyper(R = 2, nsamp = 1e+05, nsamp.check = 5000, only.iid = TRUE)
    a.iid <- priors$a.iid
    b.iid <- priors$b.iid
    a.rw <- priors$a.iid
    b.rw <- priors$b.iid
    a.icar <- priors$a.iid
    b.icar <- priors$b.iid
    
    #################################################################### # remove NA rows? e.g. if no 10-14 available
      na.count <- apply(data, 1, function(x) {
        length(which(is.na(x)))
      })
      to_remove <- which(na.count == 6)
      if (length(to_remove) > 0)    data <- data[-to_remove, ]
    #################################################################### get the list of region and numeric index in one data frame
    if(!is.spatial){
      region_names <- regions <- "All"
      region_count <- S <- 1
      dat <- cbind(data, region_number = 0)
    }else{
      region_names <- colnames(Amat) 
      region_count <- S <- length(region_names)
      regions <- data.frame(region = region_names, region_number = seq(1, region_count))      
      # -- merging in the alphabetical region number -- #
      dat <- merge(data, regions, by = "region")
    }
    
    # -- creating IDs for the spatial REs -- #
    dat$region.struct <- dat$region.unstruct <- dat$region.int <- dat$region_number
    
    ################################################################### 
    ## get the list of region and numeric index in one data frame
    if(is.yearly){
      n <- year.range[2] - year.range[1] + 1
      if(n %% m  != 0) stop("The year.range specification is not a multiple of m. Please check that  year.range contains the first and last  year of the periods used. For example, if the last period is 2015-2019, the second element in year.range should be 2019.")
      nn <- n %/% m
      N <- n + nn
      rw.model <- INLA::inla.rgeneric.define(model = rw.new,
                                       n = n, 
                                       m = m,
                                       order = rw,
                                       tau = exp(10),
                                       shape0 = a.rw,
                                       rate0 = b.rw) 
      iid.model <- INLA::inla.rgeneric.define(model = iid.new,
                                             n = n, 
                                             m = m,
                                             tau = exp(10),
                                             shape0 = a.iid,
                                             rate0 = b.iid)

      rw.model.pc <- INLA::inla.rgeneric.define(model = rw.new.pc,
                                       n = n, 
                                       m = m,
                                       order = rw,
                                       tau = exp(10),
                                       u0 = pc.u,
                                       alpha0 = pc.alpha) 
      iid.model.pc <- INLA::inla.rgeneric.define(model = iid.new.pc,
                                             n = n, 
                                             m = m,
                                             tau = exp(10),
                                             u0 = pc.u,
                                             alpha0 = pc.alpha) 
      if(is.spatial){
         st.model <- INLA::inla.rgeneric.define(model = st.new,
                                       n = n, 
                                       m = m,
                                       order = st.rw,
                                       S = region_count,
                                       Amat = Amat,
                                       type = type.st,
                                       tau = exp(10),
                                       shape0 = a.iid,
                                       rate0 = b.iid)
         st.model.pc <- INLA::inla.rgeneric.define(model = st.new.pc,
                                       n = n, 
                                       m = m,
                                       order = st.rw,
                                       S = region_count,
                                       Amat = Amat,
                                       type = type.st,
                                       tau = exp(10),
                                       u0 = pc.u,
                                       alpha0 = pc.alpha) 
       }
      
      year.label_new <- c(as.character(c(year.range[1]:year.range[2])), year.label)
      time.index <- cbind.data.frame(idx = 1:N, Year = year.label_new)
      constr = list(A = matrix(c(rep(1, n), rep(0, nn)), 1, N), e = 0)
      
      # sum to zero in time for each region
      tmp <- matrix(0, S, N*S)
      for(i in 1:S){
        tmp[i, ((i-1)*n + 1) : (i*n)] <- 1
      }
      
      
      # sum to zero in space for each time
      if(!is.null(Amat)){
        inla.bym.constr.internal = utils::getFromNamespace("inla.bym.constr.internal", "INLA")
        R4 = Amat
        if(sum(R4 > 0 & R4 < 1) != 0){
          for(row in 1:nrow(R4)){
            idx <- which(R4[row,] > 0 & R4[row,] < 1)
            R4[row,idx] <- 1
          }
        }
        diag(R4) <- 0
        diag <- apply(R4, 1, sum)
        R4[R4 != 0] <- -1
        diag(R4) <- diag
        Q1 <- inla.bym.constr.internal(R4, adjust.for.con.comp = TRUE)
        tmp2 <- matrix(0, n*Q1$rankdef, N*S)

        for(j in 1:Q1$rankdef){
           for(i in 1:n){
              this_t_i <- which((1:(n*S)) %% n == i-1)
              this_t_i <- this_t_i[Q1$constr$A[j, ] == 1]
              tmp2[i + (j-1)*n , this_t_i] <- 1
           }          
        }
      }else{
        tmp2 = NULL
      }

      reference <- if (!is.null(Amat) && Q1$rankdef > 0L) {
        apply(as.matrix(Q1$constr$A), 1L, function(x) which(x != 0)[1L])
      } else {
        1L
      }
      tmp <- rbind(tmp[-reference, , drop = FALSE], tmp2)
      
      if(is.null(tmp)){
        constr.st <- NULL
      }else{
        constr.st <- list(A = tmp, e = rep(0, dim(tmp)[1]))
      }
      years <- data.frame(year = year.label_new[1:N], year_number = seq(1, N))
    }else if(is.temporal){
      n <- 0
      N <- nn <- length(year.label)
      years <- data.frame(year = year.label, year_number = seq(1, N))      
    }else{
      n <- 0
      N <- nn <- 1
      years <- data.frame(year = NA, year_number = 1)
    }
    
    # -- creating IDs for the temporal REs -- #
    if(is.yearly){
      dat$time.unstruct <- dat$time.struct <- dat$time.int <- years[match(dat$years, years[, 1]), 2]
    }else{
      dat$time.unstruct <- dat$time.struct <- dat$time.int <- years[match(dat$years, years[, 1]), 2]
    }
    

    # -- these are the area X time options -- #
    # The new structure takes the following order
    # (x_11, ..., x_1T, ..., x_S1, ..., x_ST, xx_11, ..., xx_1t, ..., xx_S1, ..., xx_St)
    #  x_ij : random effect of region i, year j 
    # xx_ik : random effect of region i, period k
    if(is.yearly){
      x <- rbind(expand.grid(1:n, 1:region_count), 
                 expand.grid((n+1):N, 1:region_count))
    }else{
      x <- expand.grid(1:N, 1:region_count)
    }
    time.area <- data.frame(region_number = x[, 2], time.unstruct = x[, 1], time.area = c(1:nrow(x)))
    # fix for 0 instead of 1 when no geo file provided
    if(!is.spatial){
      time.area$region_number <- 0
    }
    ################################################################## get the number of surveys
    if(survey.effect){
          if("survey" %in% colnames(data) == FALSE) stop("survey.effect is set to TRUE, but no survey column in the input data")
          survey_count <- length(table(data$survey))
          if(survey_count <= 1){
            warning("survey.effect is set to TRUE, but only one survey index is provided, the survey effect has been removed.")
            survey.effect <- FALSE
          }
    }
      
    # -- merge these all into the data sets -- #
    newdata <- dat
    if (survey.effect) {
      newdata$survey.id <- match(newdata$survey, unique(newdata$survey))
      survey.table <- data.frame(survey = unique(newdata$survey), survey.id = 1:survey_count)
    }else{
      newdata$survey.id <- NA
      survey.table <- NULL
    }
    if(is.spatial && is.temporal){
      newdata <- merge(newdata, time.area, by = c("region_number", "time.unstruct"))
    }else{
      newdata$time.area <- NA
    }


    if(!is.null(X)){
      by <- NULL
      if("region" %in% colnames(X)){
        by <- c(by, "region")
      }
      if("years" %in% colnames(X)){
        by <- c(by, "years")
      }
      covariate.names <- colnames(X)[colnames(X) %in% by == FALSE]
      if(length(covariate.names) == 0){
        warning("The X argument is specified but no covariate identified.")
        X <- NULL
      }
      if("region" %in% by && (!"years" %in% by)){
        for(ii in unique(newdata$region)){
          which <- which(X$region == ii)
          if(length(which) == 0){
            stop(paste("Missing region in the covariate matrix:", ii))
          }
          if(length(which) > 1) stop(paste("Duplicated covariates for region", ii))
          if(sum(is.na(X[which, ])) > 0) stop("NA in covariate matrix.")
        }
      }else if((!"region" %in% by) && "years" %in% by){
        for(tt in unique(newdata$years)){
          which <- which(X$years == tt)
          if(length(which) == 0){
            stop(paste("Missing years in the covariate matrix:", tt))
          }
          if(length(which) > 1) stop(paste("Duplicated covariates for period", tt))
          if(sum(is.na(X[which, ])) > 0) stop("NA in covariate matrix.")
        }
      }else if("region" %in% by && "years" %in% by){
        for(tt in unique(newdata$years)){
          for(ii in unique(newdata$region)){
            which <- intersect(which(X$years == tt), which(X$region == ii))
            if(length(which) == 0){
              stop(paste("Missing region-years in the covariate matrix:", ii, tt))
            }
           if(length(which) > 1) stop(paste("Duplicated covariates for region-years", ii, tt))
           if(sum(is.na(X[which, ])) > 0) stop("NA in covariate matrix.")
          }
        }
      }else{
        stop("Covariate need to contain column 'region' or 'years'.")
      }
    }


    
    ########################## Model Selection ######
    
    ## -- subset of not missing and not direct estimate of 0 -- #
    exdat <- newdata
    # exdat <- exdat[!is.na(exdat$logit.est) && exdat$logit.est > (-20), ]
    for(i in 1:N){
      tmp<-exdat[match(unique(exdat$region), exdat$region), ]
      tmp$time.unstruct<-tmp$time.struct<- tmp$time.int <- i
      tmp$logit.est<-tmp$logit.prec<-tmp$survey<-tmp$survey.id <- NA
      tmp <- tmp[, colnames(tmp) != "time.area"]
      tmp <- merge(tmp, time.area, by = c("region_number", "time.unstruct"))
      tmp$years<-years[i, 1]
      tmp$mean <- tmp$lower <- tmp$upper <- tmp$var.est <- NA
      if("mean.nohiv" %in% colnames(data)){
        tmp$mean.nohiv <- tmp$lower.nohiv <- tmp$upper.nohiv <- tmp$var.est.nohiv<- tmp$logit.prec.nohiv<- tmp$logit.est.nohiv <- NA          
      }
      exdat<-rbind(exdat,tmp)   
    }
   if(!is.null(X)){
    exdat <- exdat[, colnames(exdat) %in% covariate.names == FALSE]
    Xnew <- expand.grid(time.struct = 1:N, region.struct = 1:S)
    if(!is.spatial) Xnew$region.struct <- 0
    Xnew[, covariate.names] <- NA
    for(i in 1:dim(Xnew)[1]){
      tt <- ifelse(Xnew$time.struct[i] > n, Xnew$time.struct[i] - n, (Xnew$time.struct[i]-1) %/% m + 1)
      ii <- ifelse(!is.spatial, 1, Xnew$region.struct[i])
      if("region" %in% by && (!"years" %in% by)){
        which <- which(X$region == region_names[ii])
      }else if((!"region" %in% by) && "years" %in% by){
        which <- which(X$years == year.label[tt]) 
      }else{
        which <- intersect(which(X$years == year.label[tt]), which(X$region == region_names[ii]))
      }
      Xnew[i, covariate.names] <- X[which, covariate.names]
    }
    exdat <- merge(exdat, Xnew, by = c("time.struct", "region.struct"))
   }
  
  if(is.main.ar){
    exdat$time.slope <- exdat$time.struct 
    center <- (N+1)/2 + 1e-5 # avoid exact zero in the lincomb creation
    exdat$time.slope <- (exdat$time.slope  - center) / (N-1)
    exdat$region.slope <- exdat$region.struct
  }

  if(has.st.slope){
              # Find u* so that P(|beta| * t.range > u0) = alpha
              #                 where beta ~ Normal(0, tau)
              #                        tau ~ PC(u*, alpha)
              rescale_U <- function(u0, alpha, t.range, tol = 1e-4){

                  sim_alpha <- function(ustar, u0, alpha, t.range){
                        precVal = INLA::inla.pc.rprec(1e6, u = ustar, alpha = alpha)
                        stdDev = 1/sqrt(precVal)
                        betaSim = stats::rnorm(1e6, mean = 0, sd = stdDev)
                        betaSim = abs(betaSim) * t.range 
                        alpha1 <- sum(betaSim > u0) / length(betaSim)
                        return(alpha1)
                  }

                  ustar <- u0 / t.range 
                  ustar.min <- 0
                  ustar.max <- u0 * 2
                  itr = 1
                  while(itr < 10){
                    alpha.max <-  sim_alpha(ustar.max, u0, alpha, t.range)
                    if(alpha.max > alpha){
                      break
                    }else{
                      ustar.max <- ustar.max * 2
                      itr <- itr + 1
                    }
                  }

                  # ss <- al <- seq(ustar.min, ustar.max, length = 100)
                  # for(i in 1:length(ss)) al[i] = sim_alpha(ss[i], u0, alpha, t.range)
                  # plot(ss, al, type = 'l')
                  # abline(v=ustar)

                  # A stupid search...
                  alpha1 = NA
                  while(abs(alpha - alpha1) > tol || is.na(alpha1)){
                        
                        alpha1 <- sim_alpha(ustar, u0, alpha, t.range)

                        if(is.na(alpha1)) stop("Cannot identify the PC prior for the random slope.")

                        if(alpha1 < alpha && abs(alpha - alpha1) > tol){
                           ustar.min <- ustar
                           ustar <- (ustar + ustar.max) / 2
                        }else if(alpha1 > alpha && abs(alpha - alpha1) > tol){
                           ustar.max <- ustar
                           ustar <- (ustar + ustar.min) / 2
                        }
                        itr <- itr + 1
                        if(itr > 1000) stop("Failed to find the PC prior for the random slope.")
                  }

                  return(ustar)
              }

    n.slope <- if(is.yearly) n else N
    if(n.slope < 2L) stop("Region-specific slopes require at least two time points.")
    slope.time <- seq(-0.5, 0.5, length.out = n.slope)
    if(is.yearly){
      slope.time <- c(slope.time, colMeans(matrix(slope.time, nrow = m)))
    }
    exdat$st.slope <- slope.time[exdat$time.struct]
    exdat$st.slope.id <- exdat$region.struct

    t.range <- 1
    pc.st.slope.prec.u <- rescale_U(pc.st.slope.u, pc.st.slope.alpha, t.range, tol = 1e-4)
    hyperpc.slope <-  list(prec = list(prior = "pc.prec", param = c(pc.st.slope.prec.u, pc.st.slope.alpha)))
  }


  if(is.null(formula)){
        period.constr <- NULL
        # Tmax <- length(year.label)            
        # if(rw == 2) period.constr <- list(A = matrix(c(rep(1, Tmax)), 1, Tmax), e = 0)

     ## ---------------------------------------------------------
    ## Setup PC prior model
    ## ---------------------------------------------------------
    if(tolower(hyper) == "pc"){
        hyperpc1 <- list(prec = list(prior = "pc.prec", param = c(pc.u , pc.alpha)))
        pc.st.u <- ifelse(is.na(pc.st.u), pc.u, pc.st.u)
        pc.st.alpha <- ifelse(is.na(pc.st.alpha), pc.alpha, pc.st.alpha)
        hyperpc1.interact <- list(prec = list(prior = "pc.prec", param = c(pc.st.u , pc.st.alpha)))
        hyperpc2 <- list(prec = list(prior = "pc.prec", param = c(pc.u , pc.alpha)), 
                         phi = list(prior = 'pc', param = c(pc.u.phi , pc.alpha.phi)))
        hyperar1 = list(prec = list(prior = "pc.prec", param = c(pc.u , pc.alpha)), 
                        theta2 = list(prior = "pc.cor1", param = c(pc.u.cor, pc.alpha.cor)))
        hyperar2 = list(theta2 = list(prior = "pc.cor1", param = c(pc.u.cor, pc.alpha.cor)))
        ## -----------------------
        ## Period + National + PC
        ## ----------------------- 
        if(is.temporal){
            if(!is.yearly && !is.spatial){

                  formula <- logit.est ~ 
                                f(time.struct,model=paste0("rw", rw), constr = TRUE,  extraconstr = period.constr, hyper = hyperpc1) + 
                                f(time.unstruct,model="iid", hyper = hyperpc1) 

            ## -----------------------
            ## Yearly + National + PC
            ## -----------------------
            }else if(is.yearly && !is.spatial){

              formula <- logit.est ~ 
                  f(time.struct, model = rw.model.pc, diagonal = 1e-6, extraconstr = constr, values = 1:N) + 
                  f(time.unstruct,model=iid.model.pc) 
                

            ## -------------------------
            ## Period + Subnational + PC
            ## ------------------------- 
            }else if(!is.yearly && (is.spatial)){

                formula <- logit.est ~ 
                     f(time.struct,model=paste0("rw", rw), constr = TRUE,  extraconstr = period.constr, scale.model = TRUE, hyper = hyperpc1)   + 
                    f(time.unstruct,model="iid", hyper = hyperpc1) + 
                    f(region.struct, graph=Amat,model="bym2", hyper = hyperpc2, scale.model = TRUE, adjust.for.con.comp = TRUE)  

                if(type.st == 1){
                    formula <- update(formula, ~. + 
                        f(time.area,model="iid", hyper = hyperpc1.interact))
                }else if(type.st == 2){
                    if(!is.ar){
                      type2.inla <- .type2_inla_components(
                        n.region = S, n.time = N, rw.order = st.rw,
                        constr = TRUE
                      )
                      R.st <- type2.inla$Q
                      constr.st <- type2.inla$extraconstr
                      rankdef.st <- type2.inla$rankdef
                      formula <- update(formula, ~. +
                        f(time.area, model = "generic0", Cmatrix = R.st,
                          constr = FALSE, extraconstr = constr.st,
                          rankdef = rankdef.st, hyper = hyperpc1.interact))
                    }else{
                        formula <- update(formula, ~. + 
                        f(region.int,model="iid", hyper = hyperpc1.interact, group=time.int,control.group=list(model="ar", order = st.ar, hyper = hyperar2)))
                    }

                }else if(type.st == 3){
                    formula <- update(formula, ~. + 
                        f(region.int, model="besag", graph = Amat, group=time.int,control.group=list(model="iid"), hyper = hyperpc1.interact, scale.model = TRUE, adjust.for.con.comp = TRUE))
                }else{
                 
                  if(is.ar){
                    formula <- update(formula, ~. + 
                         f(region.int, model="besag", graph = Amat, group=time.int, control.group=list(model="ar", order = st.ar, hyper = hyperar2), hyper = hyperpc1.interact, scale.model = TRUE, adjust.for.con.comp = TRUE)) 
                   }else{
                        # defines type IV explicitly with constraints
                        # Use time.area as index
                        # S blocks each with time 1:T (in this code, 1:N)
                        # UPDATE for connected components:
                        # nc2 sum-to-zero constraints for each of the connected components of size >= 2. Scaled so that the geometric mean of the marginal variances in each connected component of size >= 2 is 1, and modified so that singletons have a standard Normal distribution.
                       inla.rw = utils::getFromNamespace("inla.rw", "INLA")
                       inla.scale.model.bym = utils::getFromNamespace("inla.scale.model.bym", "INLA")
                       inla.bym.constr.internal = utils::getFromNamespace("inla.bym.constr.internal", "INLA")
                       R2 <- inla.rw(N, order = st.rw, scale.model=TRUE, sparse=TRUE)
                       R4 = Amat
                      if(sum(R4 > 0 & R4 < 1) != 0){
                        for(row in 1:nrow(R4)){
                          idx <- which(R4[row,] > 0 & R4[row,] < 1)
                          R4[row,idx] <- 1
                        }
                      }
                       diag(R4) <- 0
                       diag <- apply(R4, 1, sum)
                       R4[R4 != 0] <- -1
                       diag(R4) <- diag
                       Q1 <- inla.bym.constr.internal(R4, adjust.for.con.comp = TRUE)
                       R4 <- inla.scale.model.bym(R4, adjust.for.con.comp = TRUE)
                       R <- R4 %x% R2
                       tmp <- matrix(0, S, N * S)
                       for(i in 1:S){
                         tmp[i, ((i-1)*N + 1) : (i*N)] <- 1
                       }
                       # tmp2 <- matrix(0, N, N * S)
                       # for(i in 1:N){
                       #    tmp2[i , which((1:(N*S)) %% N == i-1)] <- 1
                       # }
                       ## Sum-to-zero over connected components
                       tmp2 <- matrix(0, N * Q1$rankdef, N * S)
                       for(j in  1:Q1$rankdef){
                         for(i in 1:N){
                            this_t_i <- which((1:(N*S)) %% N == i-1)
                            this_t_i <- this_t_i[Q1$constr$A[j, ] == 1]
                            tmp2[i + (j-1)*N , this_t_i] <- 1
                         }
                       }
                       reference <- if (Q1$rankdef > 0L) {
                         apply(as.matrix(Q1$constr$A), 1L,
                               function(x) which(x != 0)[1L])
                       } else integer()
                       tmp <- rbind(tmp[-reference, , drop = FALSE], tmp2)
                       constr.st <- list(A = tmp, e = rep(0, dim(tmp)[1]))
                      formula <- update(formula, ~. + 
                          f(time.area,model="generic0", Cmatrix = R, extraconstr = constr.st, rankdef = N*S -(N - st.rw)*(S - Q1$rankdef), hyper = hyperpc1.interact))              
                   }
                }   
              
            ## ------------------------- 
            ## Yearly + Subnational + PC
            ## ------------------------- 
            }else{
                  formula <- logit.est ~ 
                      f(time.struct, model = rw.model.pc, diagonal = 1e-6, extraconstr = constr, values = 1:N) +
                      f(time.unstruct,model=iid.model.pc) + 
                      f(region.struct, graph=Amat,model="bym2", hyper = hyperpc2, scale.model = TRUE, adjust.for.con.comp = TRUE) + 
                      f(time.area,model=st.model.pc, diagonal = 1e-6, extraconstr = constr.st, values = 1:(N*S))
            }
        }else{
          formula <- logit.est ~ f(region.struct, graph=Amat,model="bym2", hyper = hyperpc2, scale.model = TRUE, adjust.for.con.comp = TRUE)
        }
       
        if(survey.effect){
          formula <- update(formula, ~. + f(survey.id, model = "iid", hyper = hyperpc1))
        }
    ## ---------------------------------------------------------
    ## Setup Gamma prior model
    ## ---------------------------------------------------------
    }else if(tolower(hyper) == "gamma"){
        if(is.temporal){
            ## ------------------- 
            ## Period + National
            ## ------------------- 
            if(!is.yearly && !is.spatial){
                formula <- logit.est ~ 
                  f(time.struct,model=paste0("rw", rw),param=c(a.rw,b.rw), constr = TRUE)  + 
                  f(time.unstruct,model="iid",param=c(a.iid,b.iid)) 
                
            ## ------------------- 
            ## Yearly + National
            ## -------------------   
            }else if(is.yearly && !is.spatial){
               formula <- logit.est ~ 
                      f(time.struct, model = rw.model, diagonal = 1e-6, extraconstr = constr, values = 1:N) + 
                      f(time.unstruct,model=iid.model) 
                
            ## ------------------- 
            ## Period + Subnational
            ## ------------------- 
            }else if(!is.yearly && (is.spatial)){
           
                formula <- logit.est ~ 
                      f(time.struct,model=paste0("rw", rw), param=c(a.rw,b.rw), scale.model = TRUE, extraconstr = period.constr)  + 
                      f(time.unstruct,model="iid",param=c(a.iid,b.iid)) + 
                      f(region.struct, graph=Amat,model="besag",param=c(a.icar,b.icar), scale.model = TRUE, adjust.for.con.comp = TRUE) + 
                      f(region.unstruct,model="iid",param=c(a.iid,b.iid)) 
                      
                if(type.st == 1){
                    formula <- update(formula, ~. + f(time.area,model="iid", param=c(a.iid,b.iid)))
                }else if(type.st == 2){
                    type2.inla <- .type2_inla_components(
                      n.region = S, n.time = N, rw.order = st.rw,
                      constr = TRUE
                    )
                    R.st <- type2.inla$Q
                    constr.st <- type2.inla$extraconstr
                    rankdef.st <- type2.inla$rankdef
                    formula <- update(formula, ~. +
                      f(time.area, model = "generic0", Cmatrix = R.st,
                        constr = FALSE, extraconstr = constr.st,
                        rankdef = rankdef.st, param = c(a.iid, b.iid)))
                }else if(type.st == 3){
                    formula <- update(formula, ~. + f(region.int,model="besag", graph = Amat, group=time.int,control.group=list(model="iid"),param=c(a.iid,b.iid), scale.model = TRUE, adjust.for.con.comp = TRUE))
                }else{
                    
                  # defines type IV explicitly with constraints
                  # Use time.area as index
                  # S blocks each with time 1:T (in this code, 1:N)
                  # UPDATE!

                 inla.rw = utils::getFromNamespace("inla.rw", "INLA")
                 inla.scale.model.bym = utils::getFromNamespace("inla.scale.model.bym", "INLA")
                 inla.bym.constr.internal = utils::getFromNamespace("inla.bym.constr.internal", "INLA")
                 R2 <- inla.rw(N, order = st.rw, scale.model=TRUE, sparse=TRUE)
                 R4 = Amat
                if(sum(R4 > 0 & R4 < 1) != 0){
                  for(row in 1:nrow(R4)){
                    idx <- which(R4[row,] > 0 & R4[row,] < 1)
                    R4[row,idx] <- 1
                  }
                }
                 diag(R4) <- 0
                 diag <- apply(R4, 1, sum)
                 R4[R4 != 0] <- -1
                 diag(R4) <- diag
                 Q1 <- inla.bym.constr.internal(R4, adjust.for.con.comp = TRUE)
                 R4 <- inla.scale.model.bym(R4, adjust.for.con.comp = TRUE)
                 R <- R4 %x% R2
                 tmp <- matrix(0, S, N * S)
                 for(i in 1:S){
                   tmp[i, ((i-1)*N + 1) : (i*N)] <- 1
                 }
                 # tmp2 <- matrix(0, N, N * S)
                 # for(i in 1:N){
                 #    tmp2[i , which((1:(N*S)) %% N == i-1)] <- 1
                 # }
                 ## Sum-to-zero over connected components
                 tmp2 <- matrix(0, N * Q1$rankdef, N * S)
                 for(j in  1:Q1$rankdef){
                   for(i in 1:N){
                      this_t_i <- which((1:(N*S)) %% N == i-1)
                      this_t_i <- this_t_i[Q1$constr$A[j, ] == 1]
                      tmp2[i + (j-1)*N , this_t_i] <- 1
                   }
                 }
                 reference <- if (Q1$rankdef > 0L) {
                   apply(as.matrix(Q1$constr$A), 1L,
                         function(x) which(x != 0)[1L])
                 } else integer()
                 tmp <- rbind(tmp[-reference, , drop = FALSE], tmp2)
                 constr.st <- list(A = tmp, e = rep(0, dim(tmp)[1]))
                 

                 formula <- update(formula, ~. + 
                        f(time.area,model="generic0", Cmatrix = R, extraconstr = constr.st, rankdef = N*S -(N - st.rw)*(S - Q1$rankdef), param=c(a.iid,b.iid)))
                }
             
              
            ## ------------------- 
            ## Yearly + Subnational
            ## ------------------- 
            }else{
                formula <- logit.est ~ 
                  f(time.struct, model = rw.model, diagonal = 1e-6, extraconstr = constr, values = 1:N) + 
                  f(time.unstruct,model=iid.model) + 
                  f(region.struct, graph=Amat,model="besag",param=c(a.icar,b.icar), scale.model = TRUE, adjust.for.con.comp = TRUE) + 
                  f(region.unstruct,model="iid",param=c(a.iid,b.iid)) + 
                  f(time.area,model=st.model, diagonal = 1e-6, extraconstr = constr.st, values = 1:(N*S)) 
            }
        }else{
           formula <- logit.est ~ f(region.struct, graph=Amat,model="besag",param=c(a.icar,b.icar), scale.model = TRUE, adjust.for.con.comp = TRUE) + 
                  f(region.unstruct,model="iid",param=c(a.iid,b.iid)) 
        }

        if(survey.effect){
          formula <- update(formula, ~. + f(survey.id, model = "iid", param=c(a.iid,b.iid)))
        }

    }else{
      stop("hyper needs to be either pc or gamma.")
    }

    if(!is.null(X)){
      formula <- as.formula(paste("logit.est~", as.character(formula)[3], "+", paste(covariate.names, collapse = " + ")))
    }

  
}
if(is.main.ar){
     formula <- update(formula, ~. -  
          f(time.struct, model = paste0("rw", rw), constr = TRUE,  extraconstr = period.constr, hyper = hyperpc1) + 
          f(time.struct, model="ar", order = ar, hyper = hyperar1, extraconstr = period.constr, constr = TRUE) + time.slope)
}
if(has.st.slope){
    formula <- update(formula, ~. +
        f(st.slope.id, st.slope, model = "iid", hyper = hyperpc.slope))
}

    mod <- formula
    

    
    # borrow the old function from INLA
    inla.uncbind0 <- function (A, name.prefix = "col"){
        if (!is.matrix(A)) 
            return(NULL)
        result = list()
        rownames(A) = NULL
        tmp.result = apply(A, 2, function(x) list(x))
        result = sapply(tmp.result, function(x) c(x))
        return(result)
    }

    
    ## ---------------------------------------------------------
    ## Subnational lincomb for projection
    ## ---------------------------------------------------------
    if(is.spatial){
      lincombs.info <- data.frame(Index = 1:(region_count*N), District = NA, Year = NA)
      index <- 0
      for(j in 1:region_count){
        for(i in 1:N){
          index <- index + 1    
          time <- rep(NA, N)
          # time.old <- rep(NA, m)
          area <- rep(NA, region_count)
          spacetime <- rep(NA, N*region_count) 
          
          space.time.id <- unique(time.area$time.area[time.area$time.unstruct == i & time.area$region_number == j])
          spacetime[space.time.id] <- 1
          time[i] <- 1
          area[j] <- 1

          time.unstruct <- time
          if(!is.null(X)){
             if("region" %in% by && (!"years" %in% by)){
                which <- which(exdat$region.struct == j)
              }else if((!"region" %in% by) && "years" %in% by){
                which <- which(exdat$time.struct == i) 
              }else{
                which <- intersect(which(exdat$time.struct == i), which(exdat$region.struct == j))
              }
            sub <- matrix(exdat[which[1], covariate.names], nrow = 1)
            colnames(sub) <- covariate.names
            XX <- inla.uncbind0(sub)
          }else{
            XX <- NULL
          }
          # INLA rejects an all-zero term, so omit the slope at the midpoint.
          if(has.st.slope && slope.time[i] != 0){
            slope <- rep(NA, region_count)
            slope[j] <- slope.time[i]
            XX <- c(XX, list(st.slope.id = slope))
          }
          
          object.name <- paste("lc", index, sep = "")
          
          lincombs.info[index, c("District", "Year")] <- c(j,i)
            if(!is.temporal){
              tmplin <- list("(Intercept)" = 1,
                            region.struct = area)
             assign(object.name, INLA::inla.make.lincomb(c(tmplin, XX)))
            }else if(is.ar && type.st == 1){
                tmplin <- list("(Intercept)" = 1,
                                time.area = spacetime,
                                time.struct= time ,
                                time.unstruct= time, 
                                # time.slope = (i - center)/(N - 1),
                                region.struct = area)
                 if(is.main.ar) tmplin <- c(tmplin, time.slope = (i - center)/(N - 1))
                 assign(object.name, INLA::inla.make.lincomb(c(tmplin, XX)))
            }else if(is.ar){
                group.area <- area
                if(has.st.slope){
                  # Grouped effects store all areas for each successive time.
                  group.area <- rep(NA, N * region_count)
                  group.area[j + (i - 1) * region_count] <- 1
                }
                tmplin <- list("(Intercept)" = 1,
                                region.int = group.area,
                                time.struct= time ,
                                time.unstruct= time,
                                # time.slope = (i - center)/(N - 1),
                                region.struct = area)
                 if(is.main.ar) tmplin <- c(tmplin, time.slope = (i - center)/(N - 1))
                assign(object.name, INLA::inla.make.lincomb(c(tmplin, XX)))
            }else if(is.yearly || type.st %in% c(1, 4) ||
                     (has.st.slope && type.st == 2)){
                 assign(object.name, INLA::inla.make.lincomb(c(list("(Intercept)" = 1,
                                      time.area = spacetime,
                                      time.struct= time ,
                                      time.unstruct= time,
                                      region.struct = area), 
                                      XX)))
            }else{
              newidx <- rep(0, j + (i - 1) * region_count)
              newidx[j + (i - 1) * region_count] <- 1
              assign(object.name, INLA::inla.make.lincomb(c(list("(Intercept)" = 1,
                                                    time.struct= time ,
                                                    time.unstruct= time,
                                                    region.struct = area,
                                                    region.int = newidx), 
                                                    XX)))
            }
          # }
           
          if(index == 1){
            lincombs.fit <- get(object.name)
            names(lincombs.fit)[index] <- object.name
          }else{
            tmp <- get(object.name)
            lincombs.fit <- c(lincombs.fit, tmp)
            names(lincombs.fit)[index] <- object.name
          }
        }
      }
      
      ##------------------------------------------------------------##
      ## National model lincomb for projection
      ##------------------------------------------------------------##
    }else{
      lincombs.info <- data.frame(Index = 1:N, District = NA, Year = NA)
      index <- 0
      for(i in 1:N){
        index <- index + 1    
        time <- rep(NA, N)
        time[i] <- 1
        time.unstruct <- time
        if(!is.null(X)){
            if("region" %in% by && (!"years" %in% by)){
              which <- which(exdat$region.struct == 0)
            }else if((!"region" %in% by) && "years" %in% by){
              which <- which(exdat$time.struct == i) 
            }else{
              which <- intersect(which(exdat$time.struct == i), which(exdat$region.struct == 0))
            }
          sub <- matrix(exdat[which[1], covariate.names], nrow = 1)
          colnames(sub) <- covariate.names
          XX <- inla.uncbind0(sub)
        }else{
          XX <- NULL
        }
        
        object.name <- paste("lc", index, sep = "")
        
        lincombs.info[index, c("District", "Year")] <- c(0,i)
        if(is.main.ar){
           tmplin <- list("(Intercept)" = 1,
                            time.struct= time ,
                            time.unstruct= time)   
          tmplin <- c(tmplin, time.slope = (i - center)/(N - 1))
          assign(object.name, INLA::inla.make.lincomb(c(tmplin, XX)))     
        }else{
          assign(object.name, INLA::inla.make.lincomb(c(list("(Intercept)" = 1,
                                                time.struct= time ,
                                                time.unstruct= time), 
                                                XX)))
        }
        
        if(index == 1){
          lincombs.fit <- get(object.name)
          names(lincombs.fit)[index] <- object.name
        }else{
          lincombs.fit <- c(lincombs.fit, get(object.name))
          names(lincombs.fit)[index] <- object.name
        }
      }
    }
    

    # Exclude the temporal IID effect from all projections.
    if(!include.time.unstruct){
      lincombs.fit <- lapply(lincombs.fit, function(lc){
        lc[vapply(lc, names, character(1)) != "time.unstruct"]
      })
    }

    fit <- INLA::inla(mod, family = "gaussian", control.compute = control.compute, data = exdat, control.predictor = list(compute = TRUE), control.family = list(hyper= list(prec = list(initial= log(1), fixed= TRUE ))), scale = exdat$logit.prec, lincomb = lincombs.fit, control.inla = control.inla, control.fixed = control.fixed, verbose = verbose)
    out <- list(model = mod, fit = fit, Amat = Amat, newdata = exdat, time = seq(0, N - 1), area = seq(0, region_count - 1), time.area = time.area, survey.table = survey.table, a.iid = a.iid, b.iid = b.iid, a.rw = a.rw, b.rw = b.rw, a.rw = a.rw, b.rw = b.rw, a.icar = a.icar, b.icar = b.icar, lincombs.info = lincombs.info, control.fixed = control.fixed, is.yearly = is.yearly, type.st = type.st, year.range = year.range, year_range = year.range, year.label = year.label, year_label = year.label, Amat = Amat, has.Amat = TRUE, is.temporal = is.temporal, msg = msg)
    class(out) <- "SUMMERmodel"
    return(out)
  } 
}

#' Smoothed direct estimates for mortality rates 
#' 
#' 
#' @description 
#' `r lifecycle::badge("deprecated")`
#' 
#' `fitINLA()` was renamed to `smoothDirect()` to create a more
#' consistent API.
#' @keywords internal
#' @export
fitINLA <- function(...) {
  lifecycle::deprecate_stop("2.0.0", "fitINLA()", "smoothDirect()")
}
