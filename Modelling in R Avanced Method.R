rm(list = ls())
## Load packages ----
library(dplyr)
library(tidyr)
library(reshape2)   # For melting data
library(ggplot2)    # For plotting
library(ggrepel)    # For plotting
library(gridExtra)  # For plotting
library(ellipse)    # For plotting
library(scales)     # For dollar signs and commas
devtools::install_version("MethylCapSig", version = "1.0.1", repos = "http://cran.us.r-project.org")
library(MethylCapSig) # For sampling from a multivariate lognormal distribution (MVLN)
## ----------------------------------------General setup-------------------------------- ----
cycle_length <- 1 # cycle length equal to one year 
n_age_init <- 65  # age at baseline
n_age_max  <- 75 # maximum age of follow up
n_cycles <- (n_age_max - n_age_init)/cycle_length # time horizon, number of cycles
n_cohort <- 1000
#* the 4 health states of the model:
v_names_states <- c("C",  # Cancer (C)
                    "R", # Remision (R)
                    "RD", # Recidive (RD)
                    "D")  # Dead (D)

n_states <- length(v_names_states)   # number of health states 
n_states
###-------------------------------------------------- Tunnel inputs----------------------------------------

# Number of tunnels, note: in our example the number of tunnels is identical to the number of cycles
n_tunnel_size <- n_cycles
# Vector with cycles for tunnels
v_cycles_tunnel <- 1:n_tunnel_size
# Vector with names for tunnel states of Remision state
v_Remision_tunnel <- paste ("R_", seq (1, n_tunnel_size), "Yr", sep = "")
# Create variables for model with tunnels
v_names_states_tunnels <- c("C", v_Remision_tunnel, "RD", "D") # health state names
n_states_tunnels <- length(v_names_states_tunnels)         # number of health states
### ----------------------------------Discounting factors ---------------------------------------------------
d_c <- 0.025 # annual discount rate for costs 
d_e <- 0.025 # annual discount rate for QALYs


###-------------------------------------------- Strategies--------------------------------------- ----
v_names_str <- c("Standard of care",      # store the strategy names
                 "Innovative therapy") 
n_str <- length (v_names_str)        # number of strategies
###----------------------------------------- State rewards----------------------------------------------
# Standard of care 
#### Costs ----
c_C <- 4000 # annual cost of being Cancer
c_R <- 1000 # annual cost of being Remision
c_RD<- 5000 # annual cost of being Recidive
c_D <- 0     # annual cost of being dead
#### Utilities ----
u_C <-0.4  # annual utility of being Cancer
u_R<-0.7 # annual utility of being Remision
u_RD <-0.35  # annual utility of being Recidive
u_D <- 0   # annual utility of being dead

## Innovative Therapie
#### Costs ----
c_C2<- 6000 # annual cost of being Cancer
c_R2<- 1000 # annual cost of being Remision
c_RD2 <- 5000 # annual cost of being Recidive
c_D2<- 0     # annual cost of being dead
#### Utilities ----
u_C2<- 0.4  # annual utility of being Cancer
u_R2<- 0.7 # annual utility of being Remision
u_RD2<- 0.35  # annual utility of being Recidive
u_D2 <- 0   # annual utility of being dead


##-----------------------------------Transition probabilities ------------------------------------------------
## Standard of care 
p_C_to_R <- 0.4 # probability of remision when you are Cancer
p_C_to_D <- 0.15 # probability of death when you are Cancer 
p_R_to_D <- 0.05 # probability of death when you are remision
p_R_to_R <- 0.5 # probability of stay in remision
p_RD_to_D <- 0.3 # probability of death when you are recidive


## Innovative Therapie

p_C_to_R2 <- 0.5 # probability of remision when you are Cancer
p_C_to_D2 <- 0.1 # probability of death when you are Cancer 
p_R_to_D2 <- 0.05 # probability of death when you are remision
p_R_to_R2 <- 0.5 # probability of stay in remision

p_RD_to_D2 <- 0.3 # probability of death when you are recidive

# Process model inputs ---- 
## Probability transition of death at each cycle when you are in the remission state

v_p_R_to_D <- c(0.05, 0.06, 0.06, 0.07, 0.09, 0.11, 0.14, 0.12, 0.12, 0.11) %>%
  as.matrix()
v_p_R_to_D_tunnels <- rep (v_p_R_to_D, each = 1/cycle_length)
## Probability of recidive when you are in tunnels state
v_p_R_to_RD_tunnels <- 1- p_R_to_R - v_p_R_to_D_tunnels
v_p_R_to_RD2_tunnels <- 1- p_R_to_R2 - v_p_R_to_D_tunnels


##-----------Construct state-transition models -------------
##-------- Initial state vector ----

#* All starting cancer

v_m_init_tunnels <- c(1, rep(0, n_tunnel_size), 0, 0) 

## Initialize cohort traces ----
### Initialize cohort trace for state-residence under SoC ---(ici c’est le tablo des effectifs dans chaque état de santé)
m_M_tunnels_SoC <- matrix(0, 
                          nrow     = (n_cycles + 1), ncol = n_states_tunnels, 
                          dimnames = list(0:n_cycles, v_names_states_tunnels))
#* Store the initial state vector in the first row of the cohort trace
m_M_tunnels_SoC[1, ] <- v_m_init_tunnels 
### Initialize cohort trace for state-residence under Strategy B----
#* Structure and initial states are the same as for SoC
m_M_tunnels_strB  <- m_M_tunnels_SoC # Strategy B

##-------Create transition probability arrays for strategy SoC------(ici c’est le tablo des probabilités de transition ou matrice de transition)

###--------Initialize transition probability array for strategy SoC ----
a_P_tunnels_SoC <- array(0, 
                         dim = c(n_states_tunnels, n_states_tunnels, n_cycles),
                         dimnames = list(v_names_states_tunnels, 
                                         v_names_states_tunnels, 
                                         0:(n_cycles - 1)))

### Fill in array
## From C
a_P_tunnels_SoC ["C", "C", ]  <- 1 - p_C_to_D - p_C_to_R
a_P_tunnels_SoC ["C", v_Remision_tunnel [1], ] <- p_C_to_R
a_P_tunnels_SoC ["C", "D", ]  <- p_C_to_D

## From R   
for (i in 1:n_tunnel_size) {
  a_P_tunnels_SoC[v_Remision_tunnel[i], "D", ]  <- v_p_R_to_D_tunnels[i]
  a_P_tunnels_SoC[v_Remision_tunnel[i], "RD", ]<- v_p_R_to_RD_tunnels[i]
  if (i == n_tunnel_size) {
    # If reaching last tunnel state, ensure that the cohort that does not
    # transition out of the Remision state, remain in the last Remision tunnel state
    a_P_tunnels_SoC[v_Remision_tunnel[i],
                    v_Remision_tunnel[i], ] <- p_R_to_R
  } else{
    a_P_tunnels_SoC[v_Remision_tunnel[i], 
                    v_Remision_tunnel[i + 1], ] <- p_R_to_R
  }
}
## From RD
a_P_tunnels_SoC["RD", "RD", ] <- 1 - p_RD_to_D
a_P_tunnels_SoC["RD", "D", ]  <- p_RD_to_D
## From D
a_P_tunnels_SoC["D", "D", ] <- 1


##-------------Create transition probability arrays for strategy B----------

###---- Initialize transition probability array for strategy B ----
a_P_tunnels_strB <- array(0, 
                          dim = c(n_states_tunnels, n_states_tunnels, n_cycles),
                          dimnames = list(v_names_states_tunnels, 
                                          v_names_states_tunnels, 
                                          0:(n_cycles - 1)))

### Fill in array
## From C
a_P_tunnels_strB ["C", "C", ]  <- 1 - p_C_to_D2 - p_C_to_R2
a_P_tunnels_strB ["C", v_Remision_tunnel [1], ] <- p_C_to_R2 
a_P_tunnels_strB ["C", "D", ]  <- p_C_to_D2
## From R   
for (i in 1:n_tunnel_size) {
  a_P_tunnels_strB[v_Remision_tunnel[i], "D", ]  <- v_p_R_to_D_tunnels[i]
  a_P_tunnels_strB[v_Remision_tunnel[i], "RD", ] <- v_p_R_to_RD_tunnels[i]
  if (i == n_tunnel_size) {
    # If reaching last tunnel state, ensure that the cohort that does not
    # transition out of the Remision state, remain in the last Remision tunnel state
    a_P_tunnels_strB[v_Remision_tunnel[i],
                     v_Remision_tunnel[i], ] <- p_R_to_R2
    
  } else{
    a_P_tunnels_strB[v_Remision_tunnel[i], 
                     v_Remision_tunnel[i + 1], ]<- p_R_to_R2
  }
}
## From RD
a_P_tunnels_strB["RD", "RD", ] <- 1 - p_RD_to_D2
a_P_tunnels_strB["RD", "D", ]  <- p_RD_to_D2

## From D
a_P_tunnels_strB["D", "D", ] <- 1

check_transition_probability <- function(a_P,
                                         err_stop = FALSE,
                                         verbose = FALSE) {
  
  a_P <- as.array(a_P)
  
  # Verify if a_P is 2D or 3D matrix
  n_dim <- length(dim(a_P))
  # If a_P is a 2D matrix, convert to a 3D array
  if (n_dim < 3){
    a_P <- array(a_P, dim = list(nrow(a_P), ncol(a_P), 1),
                 dimnames = list(rownames(a_P), colnames(a_P), "Time independent"))
  }
  # Check which entries are not valid
  m_indices_notvalid <- arrayInd(which(a_P < 0 | a_P > 1),
                                 dim(a_P))
  
  if(dim(m_indices_notvalid)[1] != 0){
    v_rows_notval   <- rownames(a_P)[m_indices_notvalid[, 1]]
    v_cols_notval   <- colnames(a_P)[m_indices_notvalid[, 2]]
    v_cycles_notval <- dimnames(a_P)[[3]][m_indices_notvalid[, 3]]
    
    df_notvalid <- data.frame(`Transition probabilities not valid:` =
                                matrix(paste0(paste(v_rows_notval, v_cols_notval, sep = "->"),
                                              "; at cycle ",
                                              v_cycles_notval), ncol = 1),
                              check.names = FALSE)
    
    if(err_stop) {
      stop("Not valid transition probabilities\n",
           paste(capture.output(df_notvalid), collapse = "\n"))
    }
    
    if(verbose){
      warning("Not valid transition probabilities\n",
              paste(capture.output(df_notvalid), collapse = "\n"))
    }
  }
}

check_sum_of_transition_array <- function(a_P,
                                          n_rows = NULL,
                                          n_states = NULL,
                                          n_cycles,
                                          err_stop = TRUE,
                                          verbose  = TRUE) {
  
  if (!is.null(n_rows) & !is.null(n_states)) {
    stop("Pick either n_rows or n_states, not both.")
  }
  
  if (is.null(n_rows) & is.null(n_states)) {
    stop("Need to specify either n_rows or n_states, but not both.")
  }
  
  if (!is.null(n_rows)) {
    n_states <- n_rows
  }
  
  a_P <- as.array(a_P)
  d <- length(dim(a_P))
  # For matrix
  if (d == 2) {
    valid <- sum(rowSums(a_P))
    if (abs(valid - n_states) > 0.01) {
      if(err_stop) {
        stop("This is not a valid transition matrix")
      }
      
      if(verbose){
        warning("This is not a valid transition matrix")
      }
    }
  } else {
    # For array
    valid <- (apply(a_P, d, function(x) sum(rowSums(x))) == n_states)
    if (!isTRUE(all.equal(as.numeric(sum(valid)), as.numeric(n_cycles)))) {
      if(err_stop) {
        stop("This is not a valid transition array")
      }
      
      if(verbose){
        warning("This is not a valid transition array")
      }
    }
  }
}
### Check that transition probabilities are [0, 1] ----
check_transition_probability(a_P_tunnels_SoC, verbose = TRUE)
check_transition_probability(a_P_tunnels_strB, verbose = TRUE)
### Check that all rows for each slice of the array sum to 1 ----
check_sum_of_transition_array(a_P_tunnels_SoC, n_states = n_states_tunnels, n_cycles = n_cycles, verbose = TRUE)
check_sum_of_transition_array(a_P_tunnels_strB, n_states = n_states_tunnels, n_cycles = n_cycles, verbose = TRUE)

rowSums(m_M_tunnels_SoC) == 1 

##--------------- Check if transition probability arrays are valid -------------------

all_in_0_1 <- all(a_P_tunnels_SoC >= 0 & a_P_tunnels_SoC <= 1)
all_in_0_1
all1_in_0_1 <- all(a_P_tunnels_strB >= 0 & a_P_tunnels_strB <= 1)
all1_in_0_1
if (all_in_0_1) {
  print("Tous les éléments sont compris entre 0 et 1.")
} else {
  print("Certains éléments ne sont pas compris entre 0 et 1.")
}

##---------------Create transition dynamics arrays --------------------------------

#* These arrays will capture transitions from each state to another over time 
### Initialize transition dynamics array for strategy SoC ----
a_A_tunnels_SoC <- array(0,
                         dim = c(n_states_tunnels, n_states_tunnels, n_cycles + 1),
                         dimnames = list(v_names_states_tunnels, v_names_states_tunnels, 0:n_cycles))


#* Set first slice of A with the initial state vector in its diagonal
diag(a_A_tunnels_SoC[, , 1]) <- v_m_init_tunnels
### Initialize transition-dynamics array for strategy B ----
#* Structure and initial states are the same as for SoC
a_A_tunnels_strB  <- a_A_tunnels_SoC

## -------------------Within-cycle correction (WCC) using Simpson's 1/3 rule-------------- ----
gen_wcc <- function (n_cycles, method = c("Simpson1/3", "half-cycle", "none")) 
{
  if (n_cycles <= 0) {
    stop("Number of cycles should be positive")
  }
  method <- match.arg(method)
  n_cycles <- as.integer(n_cycles)
  if (method == "Simpson1/3") {
    v_cycles <- seq(1, n_cycles + 1)
    v_wcc <- ((v_cycles%%2) == 0) * (2/3) + ((v_cycles%%2) != 0) * (4/3)
    v_wcc[1] <- v_wcc[n_cycles + 1] <- 1/3
  }
  if (method == "half-cycle") {
    v_wcc <- rep(1, n_cycles + 1)
    v_wcc[1] <- v_wcc[n_cycles + 1] <- 0.5
  }
  if (method == "none") {
    v_wcc <- rep(1, n_cycles + 1)
  }
  return(v_wcc)
}
v_wcc <- gen_wcc(n_cycles = n_cycles,  
                 method = "Simpson1/3") # vector of wcc

### Discount weight for costs and effects ----
v_dwc  <- 1 / ((1 + (d_c * cycle_length)) ^ (0:n_cycles))
v_dwe  <- 1 / ((1 + (d_e * cycle_length)) ^ (0:n_cycles))

##--------------------------------Run Markov model ------------------------------------
#* Iterative solution of state-residence dependent 
for (t in 1:n_cycles) {
  ## Fill in cohort trace (Probability transition)
  # For SoC
  m_M_tunnels_SoC[t + 1, ]   <- m_M_tunnels_SoC[t, ] %*% a_P_tunnels_SoC[, , t]
  
  # For strategy B
  m_M_tunnels_strB[t + 1, ]  <- m_M_tunnels_strB[t, ] %*% a_P_tunnels_strB[, , t]
  
  ## Fill in transition-dynamics array 
  # For SoC
  a_A_tunnels_SoC[, , t + 1]   <- diag(m_M_tunnels_SoC[t, ]) %*% a_P_tunnels_SoC[, , t]
  a_A_tunnels_SoC[, , t + 1]
  # For strategy B
  a_A_tunnels_strB[, , t + 1]  <- diag(m_M_tunnels_strB[t, ]) %*% a_P_tunnels_strB[, , t] 
  
}
#* Create aggregated trace  (effectif de la Pop)
m_M_tunnels_SoC_sum <- cbind(C  = m_M_tunnels_SoC[, "C"], 
                             R = rowSums(m_M_tunnels_SoC[, 2:(n_tunnel_size + 1)]), 
                             RD = m_M_tunnels_SoC[, "RD"],
                             D  = m_M_tunnels_SoC[, "D"])

m_M_tunnels_strB_sum <- cbind(C  = m_M_tunnels_strB[, "C"], 
                              R = rowSums(m_M_tunnels_strB[, 2:(n_tunnel_size + 1)]), 
                              RD = m_M_tunnels_strB[, "RD"],
                              D  = m_M_tunnels_strB[, "D"])

## Store the cohort traces in a list ----
l_m_M <- list(m_M_tunnels_SoC_sum,      
              m_M_tunnels_strB_sum)

names(l_m_M) <- v_names_str

## Store the transition dynamics array for each strategy in a list ----
l_a_A <- list(a_A_tunnels_SoC,
              a_A_tunnels_strB)

names(l_a_A) <- v_names_str

# Plot Outputs ----
#* (Functions included in "R/Functions.R"; depends on the `ggplot2` package)
## Plot the cohort trace for strategy SoC ----
plot_trace <- function(m_M) {
  df_M      <- data.frame(Cycle = 0:n_cycles, m_M, check.names = F)
  df_M_long <- tidyr::gather(df_M, key = `Health State`, value, 2:ncol(df_M))
  df_M_long$`Health State` <- factor(df_M_long$`Health State`, levels = v_names_states)
  gg_trace <- ggplot(df_M_long, aes(x = Cycle, y = value, 
                                    color = `Health State`, linetype = `Health State`)) +
    geom_line(linewidth = 1) +
    xlab("Cycle") +
    ylab("Proportion of the cohort") +
    theme_bw(base_size = 14) +
    theme(legend.position  = "bottom", 
          legend.background = element_rect(fill = NA)) 
  
  return(gg_trace) 
}

plot_trace(m_M_tunnels_SoC_sum)
## Plot the cohort trace for all strategies ----
## Plot the cohort trace for all strategies ----
plot_trace_strategy <- function(l_m_M){
  n_str <- length(l_m_M) 
  l_df_M <- lapply(l_m_M, as.data.frame)
  df_M_strategies <- data.table::rbindlist(l_df_M, use.names = T, 
                                           idcol = "Strategy")
  df_M_strategies$Cycle <- rep(0:n_cycles, n_str)
  m_M_plot <- tidyr::gather(df_M_strategies, key = `Health State`, value, 
                            2:(ncol(df_M_strategies)-1))
  m_M_plot$`Health State`    <- factor(m_M_plot$`Health State`, levels = v_names_states)
  m_M_plot$Strategy <- factor(m_M_plot$Strategy, levels = v_names_str)
  p <- ggplot(m_M_plot, aes(x = Cycle, y = value, 
                            color = Strategy, linetype = Strategy)) +
    geom_line(size = 1) +
    scale_color_brewer(palette="RdBu") +
    xlab("Cycle") +
    ylab("Proportion of the cohort") +
    theme_bw(base_size = 14) +
    theme(legend.position  = "bottom", 
          legend.background = element_rect(fill = NA)) +
    facet_wrap(~ `Health State`)
  
  return(p) 
}

plot_trace_strategy(l_m_M)

# State Rewards ----
## Scale by the cycle length ----
#* Vector of utilities per cycle for R under strategy SoC
v_u_R_SoC <- rep(u_R, n_tunnel_size)
names(v_u_R_SoC) <- v_Remision_tunnel
#* Vector of utilities under strategy SoC
v_u_SoC <- c(C  = u_C, 
             v_u_R_SoC, 
             RD = u_RD,
             D  = u_D) * cycle_length

#* Vector of costs per cycle for R under strategy SoC
v_c_R_SoC <- rep(c_R, n_tunnel_size)
names(v_c_R_SoC) <- v_Remision_tunnel
#* Vector of costs per cycle under strategy SoC
v_c_SoC <- c(C  = c_C,
             v_c_R_SoC, 
             RD = c_RD,
             D  = c_D) * cycle_length

#* Vector of utilities per cycle for R under strategy B
v_u_R2_strB <- rep(u_R2, n_tunnel_size)
names(v_u_R2_strB) <- v_Remision_tunnel
#* Vector of utilities under strategy B
v_u_strB <- c(C  = u_C2, 
              v_u_R2_strB, 
              RD = u_RD2,
              D  = u_D2) * cycle_length

#* Vector of costs per cycle for R under strategy SoC
v_c_R2_strB <- rep(c_R2, n_tunnel_size)
names(v_c_R2_strB) <- v_Remision_tunnel
#* Vector of costs per cycle under strategy SoC
v_c_strB <- c(C = c_C2,
              v_c_R2_strB, 
              RD = c_RD2,
              D = c_D2) * cycle_length
## Store state rewards ----
#* Store the vectors of state utilities for each strategy in a list 
l_u   <- list(v_u_SoC,
              v_u_strB)
#* Store the vectors of state cost for each strategy in a list 
l_c   <- list(v_c_SoC,
              v_c_strB)
#* assign strategy names to matching items in the lists
names (l_u) <- names(l_c) <- v_names_str

# Compute expected outcomes ----
#* Create empty vectors to store total utilities and costs 
v_tot_qaly <- v_tot_cost <- vector(mode = "numeric", length = n_str)
names(v_tot_qaly) <- names(v_tot_cost) <- v_names_str

## Loop through each strategy and calculate total utilities and costs ----
for (i in 1:n_str) { # i <- 1
  v_u_str  <- l_u[[i]]   # select the vector of state utilities for the i-th strategy
  v_c_str   <- l_c[[i]]   # select the vector of state costs for the i-th strategy
  a_A_tunnels_str <- l_a_A[[i]] # select the transition array for the i-th strategy
  
  ##* Array of state rewards 
  #* Create transition matrices of state utilities and state costs for the i-th strategy
  m_u_str  <- matrix(v_u_str, nrow = n_states_tunnels, ncol = n_states_tunnels, byrow = T)
  m_c_str  <- matrix(v_c_str, nrow = n_states_tunnels, ncol = n_states_tunnels, byrow = T)
  #* Expand the transition matrix of state utilities across cycles to form a transition array of state utilities
  a_R_u_str <- array(m_u_str, 
                     dim  = c(n_states_tunnels, n_states_tunnels, n_cycles + 1),
                     dimnames = list(v_names_states_tunnels, v_names_states_tunnels, 0:n_cycles))
  # Expand the transition matrix of state costs across cycles to form a transition array of state costs
  a_R_c_str <- array(m_c_str, 
                     dim = c(n_states_tunnels, n_states_tunnels, n_cycles + 1),
                     dimnames = list(v_names_states_tunnels, v_names_states_tunnels, 0:n_cycles))
  ###* Expected QALYs and costs for all transitions per cycle 
  #* QALYs = life years x QoL
  #* Note: all parameters are annual in our example. In case your own case example is different make sure you correctly apply.
  
  a_Y_c_str <- a_A_tunnels_str * a_R_c_str
  a_Y_u_str <- a_A_tunnels_str * a_R_u_str 
  ###* Expected QALYs and costs per cycle
  ##* Vector of QALYs and costs
  #margin = 3 n'est généralement pas utilisé dans les matrices 2D standard. Il devient pertinent #lorsqu'il s'agit de tableaux 3D ou de tableaux de plus grande dimension par exple array(1:24, dim = c(2, 3, 4). Si notre tableau est plus petit nous allons utiliser margin = 2
  v_qaly_str <- apply(a_Y_u_str, 3, sum) # sum the proportion of the cohort across transitions 
  v_cost_str <- apply(a_Y_c_str, 3, sum) # sum the proportion of the cohort across transitions
  ##* Discounted total expected QALYs and Costs per strategy and apply within-cycle correction if applicable
  #* QALYs
  v_tot_qaly[i] <- t(v_qaly_str) %*% (v_dwe * v_wcc)
  #* Costs
  v_tot_cost[i] <- t(v_cost_str) %*% (v_dwc * v_wcc)
}



# Cost-effectiveness analysis (CEA) ----
## Incremental cost-effectiveness ratios (ICERs) ----
### Vector of costs
# Déterminer les qaly et couts totaux (?) de chaque stratégie en exécutant respectivement (v_tot_qaly)   et v_tot_cost

n_tot_qaly_SoC <- 1.886333
n_tot_qaly_strB <-2.057682 
n_tot_cost_SoC <-13601.93
n_tot_cost_strB <-16354.72
c_incr<- n_tot_cost_strB- n_tot_cost_SoC
c_incr
q_incr <- n_tot_qaly_strB - n_tot_qaly_SoC
q_incr
# Incremental cost-effectiveness ratio
ICER <- c_incr/q_incr
ICER

## Vector with discounted net monetary benefits (NMB)
n_wtp <- 30000
v_nmb <- v_tot_qaly * n_wtp - v_tot_cost

## data.frame with discounted costs, effectiveness and NMB
df_ce <- data.frame(Strategy = v_names_str,
                    Cost     = v_tot_cost,
                    Effect   = v_tot_qaly,
                    NMB      = v_nmb)
df_ce
##* Function included in "R/Functions.R"; depends on the `dplyr` package
#* The latest version can be found in `dampack` package

compute_icers <- function(non_d) {
  if (nrow(non_d) > 1) {
    non_d[1, "ICER"] <- NA
    for (i in 2:nrow(non_d)) {
      inc_cost <- (non_d[i, "Cost"] - non_d[i - 1, "Cost"])
      inc_effect <- (non_d[i, "Effect"] - non_d[i - 1, "Effect"])
      non_d[i, "Inc_Cost"] <- inc_cost
      non_d[i, "Inc_Effect"] <- inc_effect
      non_d[i, "ICER"] <- inc_cost / inc_effect
    }
  } else {
    # don't calculate ICER if only one strategy
    non_d[1, c("ICER", "Inc_Cost", "Inc_Effect")] <- NA
  }
  return(non_d)
}
calculate_icers <- function(cost, effect, strategies) {
  # checks on input
  n_cost <- length(cost)
  n_eff <- length(effect)
  n_strat <- length(strategies)
  if (n_cost != n_eff | n_eff != n_strat) {
    stop("cost, effect, and strategies must all be vectors of the same length", call. = FALSE)
  }
  
  # coerce to character, in case they are provided as numeric
  char_strat <- as.character(strategies)
  
  # create data frame to hold data
  df <- data.frame("Strategy" = char_strat,
                   "Cost" = cost,
                   "Effect" = effect,
                   stringsAsFactors = FALSE)
  nstrat <- nrow(df)
  
  # if only one strategy was provided, return df with NAs for incremental
  if (nstrat == 1) {
    df[, c("ICER", "Inc_Cost", "Inc_Effect")] <- NA
    return(df)
  }
  
  # three statuses: dominated, extended dominated, and non-dominated
  d <- NULL
  
  # detect dominated strategies
  # dominated strategies have a higher cost and lower effect
  df <- df %>%
    arrange(.data$Cost, desc(.data$Effect))
  
  # iterate over strategies and detect (strongly) dominated strategies
  # those with higher cost and equal or lower effect
  for (i in 1:(nstrat - 1)) {
    ith_effect <- df[i, "Effect"]
    for (j in (i + 1):nstrat) {
      jth_effect <- df[j, "Effect"]
      if (jth_effect <= ith_effect) {
        # append dominated strategies to vector
        d <- c(d, df[j, "Strategy"])
      }
    }
  }
  
  # detect weakly dominated strategies (extended dominance)
  # this needs to be repeated until there are no more ED strategies
  ed <- vector()
  continue <- TRUE  # ensure that the loop is run at least once
  while (continue) {
    # vector of all dominated strategies (strong or weak)
    dom <- union(d, ed)
    
    # strategies declared to be non-dominated at this point
    nd <- setdiff(strategies, dom)
    
    # compute icers for nd strategies
    nd_df <- df[df$Strategy %in% nd, ] %>%
      compute_icers()
    
    # number non-d
    n_non_d <- nrow(nd_df)
    
    # if only two strategies left, we're done
    if (n_non_d <= 2) {
      break
    }
    
    # strategy identifiers for non-d
    nd_strat <- nd_df$Strategy
    
    # now, go through non-d strategies and detect any
    # with higher ICER than following strategy
    ## keep track of whether any ED strategies are picked up
    # if not, we're done - exit the loop
    new_ed <- 0
    for (i in 2:(n_non_d - 1)) {
      if (nd_df[i, "ICER"] > nd_df[i + 1, "ICER"]) {
        ed <- c(ed, nd_strat[i])
        new_ed <- new_ed + 1
      }
    }
    if (new_ed == 0) {
      continue <- FALSE
    }
  }
  
  # recompute icers without weakly dominated strategies
  nd_df_icers <- nd_df[!(nd_df$Strategy %in% dom), ] %>%
    mutate(Status = "ND") %>%
    compute_icers()
  
  # dominated and weakly dominated
  d_df <- df[df$Strategy %in% d, ] %>%
    mutate(ICER = NA, Status = "D")
  
  ed_df <- df[df$Strategy %in% ed, ] %>%
    mutate(ICER = NA, Status = "ED")
  
  # when combining, sort so we have ref,ND,ED,D
  results <- bind_rows(d_df, ed_df, nd_df_icers) %>%
    arrange(desc(.data$Status), .data$Cost, desc(.data$Effect))
  
  # re-arrange columns
  results <- results %>%
    select(.data$Strategy, .data$Cost, .data$Effect,
           .data$Inc_Cost, .data$Inc_Effect, .data$ICER, .data$Status)
  # declare class of results
  class(results) <- c("icers", "data.frame")
  return(results)
}


df_cea <- calculate_icers(cost       = v_tot_cost, 
                          effect     = v_tot_qaly,
                          strategies = v_names_str)
df_cea
## CEA table in proper format ----
format_table_cea <- function(table_cea) {
  colnames(table_cea)[colnames(table_cea) 
                      %in% c("Cost", 
                             "Effect", 
                             "Inc_Cost", 
                             "Inc_Effect",
                             "ICER")] <- 
    
    c("Costs ($)", 
      "QALYs", 
      "Incremental Costs ($)", 
      "Incremental QALYs", 
      "ICER ($/QALY)") 
  
  table_cea$`Costs ($)` <- comma(round(table_cea$`Costs ($)`, 0))
  table_cea$`Incremental Costs ($)` <- comma(round(table_cea$`Incremental Costs ($)`, 0))
  table_cea$QALYs <- round(table_cea$QALYs, 2)
  table_cea$`Incremental QALYs` <- round(table_cea$`Incremental QALYs`, 2)
  table_cea$`ICER ($/QALY)` <- comma(round(table_cea$`ICER ($/QALY)`, 0))
  return(table_cea)
}
table_cea <- format_table_cea(df_cea) # Function included in "R/Functions.R"; depends on the `scales` package
table_cea

#------------ Probability Sensitivity Analysis (PSA)-------------------
# Probabilistic Sensitivity Analysis (PSA) -----
## Load model, CEA and PSA functions ----
source('R/Functions_cSTM_time_dep_state_residence.R')
source('R/Functions.R')

## List of input parameters -----
l_params_all <- list(
  # Transition probabilities,
  ## Standard of care 
  p_C_to_R <- 0.4, # probability of remision when you are Cancer
  p_C_to_D <- 0.15, # probability of death when you are Cancer 
  p_R_to_D <- 0.05, # probability of death when you are remision
  p_R_to_R <- 0.5, # probability of stay in remision
  p_RD_to_D <- 0.3, # probability of death when you are recidive
  
  
  ## Innovative Therapie
  p_C_to_R2 <- 0.5, # probability of remision when you are Cancer
  p_C_to_D2 <- 0.1, # probability of death when you are Cancer 
  p_R_to_D2 <- 0.05, # probability of death when you are remision
  p_R_to_R2 <- 0.5, # probability of stay in remision
  p_RD_to_D2 <- 0.3, # probability of death when you are recidive
  
  ## State rewards
  # Costs
  c_C  <- 4000, # annual cost of being Cancer
  c_R  <- 1000, # annual cost of being Remision
  c_RD <- 5000, # annual cost of being Recidive
  c_D    <- 0,     # annual cost of being dead
  c_C2    <- 6000, # annual cost of being Cancer
  c_R2   <- 1000, # annual cost of being Remision
  c_RD2   <- 5000, # annual cost of being Recidive
  c_D2    <- 0,     # annual cost of being dead
  
  # Utilities
  u_C    <- 0.4,  # annual utility of being Cancer
  u_R   <- 0.7, # annual utility of being Remision
  u_RD   <- 0.35,  # annual utility of being Recidive
  u_D    <- 0,   # annual utility of being dead
  
  
  u_C2    <- 0.4,  # annual utility of being Cancer
  u_R2   <- 0.7, # annual utility of being Remision
  u_RD2   <- 0.35, # annual utility of being Recidive
  u_D2    <- 0,   # annual utility of being dead
  
  # Initial and maximum ages
  n_age_init = 65,
  n_age_max = 75,
  # Discount rates
  d_c <- 0.025, # annual discount rate for costs 
  d_e <- 0.025, # annual discount rate for QALYs,
  # Cycle length
  cycle_length = 1
)

#* Store the parameter names into a vector
v_names_params <- names(l_params_all)

## Test functions to generate CE outcomes and PSA dataset ----
#* Test function to compute CE outcomes
##* Number of cycles

decision_model <- function(l_params_all, verbose = FALSE) {
  with(as.list(l_params_all), {
    n_cycles <- (n_age_max - n_age_init)/cycle_length # time horizon, number of cycles
    # Number of tunnels, note: in our example the number of tunnels is identical to the number of cycles
    n_tunnel_size <- n_cycles
    # Vector with cycles for tunnels
    v_cycles_tunnel <- 1:n_tunnel_size
    ###################### Construct state-transition models #####################
    ##* Initial state vector
    #* All starting healthy
    v_m_init_tunnels <- c(1, rep(0, n_tunnel_size), 0, 0) 
    #* Number of health states 
    n_states_tunnels    <- length(v_m_init_tunnels)
    # Vector with names for tunnel states of Remision state
    v_Remision_tunnel <- paste ("R_", seq (1, n_tunnel_size), "Yr", sep = "")
    #* Health state names
    v_names_states_tunnels <- c("C", v_Remision_tunnel, "RD", "D") # health state names
    n_states_tunnels <- length(v_names_states_tunnels)   # number of health states 
    
    ##* Initialize cohort trace for state-residence under SOC
    m_M_tunnels_SoC <- matrix(0, 
                              nrow     = (n_cycles + 1), ncol = n_states_tunnels, 
                              dimnames = list(0:n_cycles, v_names_states_tunnels))
    
    #* Store the initial state vector in the first row of the cohort trace
    m_M_tunnels_SoC[1, ] <- v_m_init_tunnels 
    
    ### Initialize cohort trace for state-residence under Strategy B----
    #* Structure and initial states are the same as for SoC
    m_M_tunnels_strB  <- m_M_tunnels_SoC # Strategy B
    
    
    ##* Initialize transition dynamics arrays which will capture transitions 
    ##* from each state to another over time for strategy SoC
    a_A_tunnels_SoC <- array(0,
                             dim = c(n_states_tunnels, n_states_tunnels, n_cycles + 1),
                             dimnames = list(v_names_states_tunnels, v_names_states_tunnels, 0:n_cycles))
    #* Set first slice of a_A_SoC with the initial state vector in its diagonal
    diag(a_A_tunnels_SoC[, , 1]) <- v_m_init_tunnels
    ### Initialize transition-dynamics array for strategy B ----
    #* Structure and initial states are the same as for SoC
    a_A_tunnels_strB  <- a_A_tunnels_SoC
    
    ##* Create transition arrays
    #* Initialize 3-D array
    a_P_tunnels_SoC <- array(0, 
                             dim = c(n_states_tunnels, n_states_tunnels, n_cycles),
                             dimnames = list(v_names_states_tunnels, 
                                             v_names_states_tunnels, 
                                             0:(n_cycles - 1)))
    
    ### Fill in array
    ## From C
    a_P_tunnels_SoC ["C", "C", ]  <- 1 - p_C_to_D - p_C_to_R
    a_P_tunnels_SoC ["C", v_Remision_tunnel [1], ] <- p_C_to_R
    a_P_tunnels_SoC ["C", "D", ]  <- p_C_to_D
    
    ## From R   
    for (i in 1:n_tunnel_size) {
      a_P_tunnels_SoC[v_Remision_tunnel[i], "D", ]  <- v_p_R_to_D_tunnels[i]
      a_P_tunnels_SoC[v_Remision_tunnel[i], "RD", ] <- 1 - p_R_to_R -  v_p_R_to_D_tunnels[i]
      if (i == n_tunnel_size) {
        # If reaching last tunnel state, ensure that the cohort that does not
        # transition out of the Remision state, remain in the last Remision tunnel state
        a_P_tunnels_SoC[v_Remision_tunnel[i],
                        v_Remision_tunnel[i], ] <- p_R_to_R
      } else{
        a_P_tunnels_SoC[v_Remision_tunnel[i], 
                        v_Remision_tunnel[i + 1], ] <- p_R_to_R
      }
    }
    ## From RD
    a_P_tunnels_SoC["RD", "RD", ] <- 1 - p_RD_to_D
    a_P_tunnels_SoC["RD", "D", ]  <- p_RD_to_D
    ## From D
    a_P_tunnels_SoC["D", "D", ] <- 1
    
    ## Create transition probability arrays for strategy B----
    ### Initialize transition probability array for strategy B ----
    a_P_tunnels_strB <- array(0, 
                              dim = c(n_states_tunnels, n_states_tunnels, n_cycles),
                              dimnames = list(v_names_states_tunnels, 
                                              v_names_states_tunnels, 
                                              0:(n_cycles - 1)))
    
    ### Fill in array
    ## From C
    a_P_tunnels_strB ["C", "C", ]  <- 1 - p_C_to_D2 - p_C_to_R2
    a_P_tunnels_strB ["C", v_Remision_tunnel [1], ]<- p_C_to_R2 
    a_P_tunnels_strB ["C", "D", ] <- p_C_to_D2
    ## From R   
    for (i in 1:n_tunnel_size) {
      a_P_tunnels_strB [v_Remision_tunnel[i], "D", ]<- v_p_R_to_D_tunnels[i]
      a_P_tunnels_strB [v_Remision_tunnel[i], "RD", ]<- 1 - p_R_to_R2 -  v_p_R_to_D_tunnels[i]
      if (i == n_tunnel_size) {
        # If reaching last tunnel state, ensure that the cohort that does not
        # transition out of the Remision state, remain in the last Remision tunnel state
        a_P_tunnels_strB [v_Remision_tunnel[i],
                          v_Remision_tunnel[i], ]<- p_R_to_R2
      } else{
        a_P_tunnels_strB [v_Remision_tunnel[i], 
                          v_Remision_tunnel[i + 1], ] <- p_R_to_R2
      }
    }
    ## From RD
    a_P_tunnels_strB ["RD", "RD",] <- 1 - p_RD_to_D2
    a_P_tunnels_strB ["RD", "D",] <- p_RD_to_D2
    ## From D
    a_P_tunnels_strB ["D", "D",] <- 1  
    
    check_sum_of_transition_array <- function(a_P,
                                              n_rows = NULL,
                                              n_states = NULL,
                                              n_cycles,
                                              err_stop = TRUE,
                                              verbose  = TRUE) {
      
      if (!is.null(n_rows) & !is.null(n_states)) {
        stop("Pick either n_rows or n_states, not both.")
      }
      
      if (is.null(n_rows) & is.null(n_states)) {
        stop("Need to specify either n_rows or n_states, but not both.")
      }
      
      if (!is.null(n_rows)) {
        n_states <- n_rows
      }
      
      a_P <- as.array(a_P)
      d <- length(dim(a_P))
      # For matrix
      if (d == 2) {
        valid <- sum(rowSums(a_P))
        if (abs(valid - n_states) > 0.01) {
          if(err_stop) {
            stop("This is not a valid transition matrix")
          }
          
          if(verbose){
            warning("This is not a valid transition matrix")
          }
        }
      } else {
        # For array
        valid <- (apply(a_P, d, function(x) sum(rowSums(x))) == n_states)
        if (!isTRUE(all.equal(as.numeric(sum(valid)), as.numeric(n_cycles)))) {
          if(err_stop) {
            stop("This is not a valid transition array")
          }
          
          if(verbose){
            warning("This is not a valid transition array")
          }
        }
      }
    }
    
    ### Check if transition probability matrices are valid
    ## Check that transition probabilities are [0, 1]
    check_transition_probability(a_P_tunnels_SoC, verbose = TRUE)
    check_transition_probability(a_P_tunnels_strB, verbose = TRUE)
    ### Check that all rows for each slice of the array sum to 1
    check_sum_of_transition_array(a_P_tunnels_SoC, n_states = n_states_tunnels, n_cycles = n_cycles, verbose = TRUE)
    check_sum_of_transition_array(a_P_tunnels_strB, n_states = n_states_tunnels, n_cycles = n_cycles, verbose = TRUE)
    rowSums(m_M_tunnels_SoC) == 1 
    #### Run Markov model ####
    ## Iterative solution of state-residence dependent cSTM
    
    for (t in 1:n_cycles) {
      ## Fill in cohort trace
      # For SoC
      m_M_tunnels_SoC[t + 1, ]   <- m_M_tunnels_SoC[t, ] %*% a_P_tunnels_SoC[, , t]
      # For strategy B
      m_M_tunnels_strB[t + 1, ]  <- m_M_tunnels_strB[t, ] %*% a_P_tunnels_strB[, , t]
      
      ## Fill in transition-dynamics array
      # For SoC
      a_A_tunnels_SoC[, , t + 1]   <- diag(m_M_tunnels_SoC[t, ]) %*% a_P_tunnels_SoC[, , t]
      # For strategy B
      a_A_tunnels_strB[, , t + 1]  <- diag(m_M_tunnels_strB[t, ]) %*% a_P_tunnels_strB[, , t] 
    }
    # Create aggregated trace
    m_M_tunnels_SoC_sum <- cbind(C  = m_M_tunnels_SoC[, "C"], 
                                 R = rowSums(m_M_tunnels_SoC[, 2:(n_tunnel_size + 1)]), 
                                 RD = m_M_tunnels_SoC[, "RD"],
                                 D  = m_M_tunnels_SoC[, "D"])
    m_M_tunnels_strB_sum <- cbind(C  = m_M_tunnels_strB[, "C"], 
                                  R = rowSums(m_M_tunnels_strB[, 2:(n_tunnel_size + 1)]), 
                                  RD = m_M_tunnels_strB[, "RD"],
                                  D  = m_M_tunnels_strB[, "D"])
    
    
    
    ## Store the cohort traces in a list
    l_m_M <- list(m_M_tunnels_SoC_sum,      
                  m_M_tunnels_strB_sum)
    names(l_m_M) <- v_names_str
    
    ## Store the transition array for each strategy in a list
    l_a_A <- list(a_A_tunnels_SoC,
                  a_A_tunnels_strB)
    names(l_a_A) <- v_names_str
    
    out <- list(n_cycles = n_cycles,
                n_tunnel_size = n_tunnel_size,
                l_m_M = l_m_M,
                l_a_A = l_a_A)
    
    return(out)
  }
  )
}
check_transition_probability <- function(a_P,
                                         err_stop = FALSE,
                                         verbose = FALSE) {
  
  a_P <- as.array(a_P)
  
  # Verify if a_P is 2D or 3D matrix
  n_dim <- length(dim(a_P))
  # If a_P is a 2D matrix, convert to a 3D array
  if (n_dim < 3){
    a_P <- array(a_P, dim = list(nrow(a_P), ncol(a_P), 1),
                 dimnames = list(rownames(a_P), colnames(a_P), "Time independent"))
  }
  # Check which entries are not valid
  m_indices_notvalid <- arrayInd(which(a_P < 0 | a_P > 1),
                                 dim(a_P))
  
  if(dim(m_indices_notvalid)[1] != 0){
    v_rows_notval   <- rownames(a_P)[m_indices_notvalid[, 1]]
    v_cols_notval   <- colnames(a_P)[m_indices_notvalid[, 2]]
    v_cycles_notval <- dimnames(a_P)[[3]][m_indices_notvalid[, 3]]
    
    df_notvalid <- data.frame(`Transition probabilities not valid:` =
                                matrix(paste0(paste(v_rows_notval, v_cols_notval, sep = "->"),
                                              "; at cycle ",
                                              v_cycles_notval), ncol = 1),
                              check.names = FALSE)
    
    if(err_stop) {
      stop("Not valid transition probabilities\n",
           paste(capture.output(df_notvalid), collapse = "\n"))
    }
    
    if(verbose){
      warning("Not valid transition probabilities\n",
              paste(capture.output(df_notvalid), collapse = "\n"))
    }
  }
}
calculate_ce_out <- function(l_params_all, n_wtp = 30000){ # User defined
  with(as.list(l_params_all), {
    # Number of cycles
    n_cycles <- (n_age_max - n_age_init)/cycle_length # time horizon, number of cycles
    # Number of tunnels, note: in our example the number of tunnels is identical to the number of cycles
    n_tunnel_size <- n_cycles
    # Vector with cycles for tunnels
    v_cycles_tunnel <- 1:n_tunnel_size
    # Vector with names for tunnel states of Sick state
    v_Remision_tunnel <- paste ("R_", seq (1, n_tunnel_size), "Yr", sep = "")    
    ### Run decision model to get transition dynamics array
    model <- decision_model(l_params_all = l_params_all)
    l_a_A <- model[["l_a_A"]]
    
    # State Rewards ----
    ## Scale by the cycle length ----
    #* Vector of utilities per cycle for R under strategy SoC
    v_u_R_SoC <- rep(u_R, n_tunnel_size)
    names(v_u_R_SoC) <- v_Remision_tunnel
    #* Vector of utilities under strategy SoC
    v_u_SoC <- c(C  = u_C, 
                 v_u_R_SoC, 
                 RD = u_RD,
                 D  = u_D) * cycle_length
    #* Vector of costs per cycle for R under strategy SoC
    v_c_R_SoC <- rep(c_R, n_tunnel_size)
    names(v_c_R_SoC) <- v_Remision_tunnel
    #* Vector of costs per cycle under strategy SoC
    v_c_SoC <- c(C = c_C,
                 v_c_R_SoC, 
                 RD = c_RD,
                 D = c_D) * cycle_length
    #* Vector of utilities per cycle for R under strategy B
    v_u_R2_strB <- rep(u_R2, n_tunnel_size)
    names(v_u_R2_strB) <- v_Remision_tunnel
    #* Vector of utilities under strategy B
    v_u_strB <- c(C  = u_C2, 
                  v_u_R2_strB, 
                  RD = u_RD2,
                  D  = u_D2) * cycle_length
    #* Vector of costs per cycle for R under strategy B
    v_c_R2_strB <- rep(c_R2, n_tunnel_size)
    names(v_c_R2_strB) <- v_Remision_tunnel
    #* Vector of costs per cycle under strategy B
    v_c_strB <- c(C = c_C2,
                  v_c_R2_strB, 
                  RD = c_RD2,
                  D = c_D2) * cycle_length
    ## Store the vectors of state utilities for each strategy in a list 
    l_u   <- list(v_u_SoC,
                  v_u_strB)   
    ## Store the vectors of state cost for each strategy in a list 
    l_c   <- list(v_c_SoC,
                  v_c_strB)
    
    # assign strategy names to matching items in the lists
    names(l_u) <- names(l_c) <- names(l_a_A) <- v_names_str
    
    ## create empty vectors to store total utilities and costs 
    v_tot_qaly <- v_tot_cost <- vector(mode = "numeric", length = n_str)
    names(v_tot_qaly) <- names(v_tot_cost) <- v_names_str
    
    #### Loop through each strategy and calculate total utilities and costs ####
    for (i in 1:n_str) { # i <- 1
      v_u_str <- l_u[[i]]   # select the vector of state utilities for the ith strategy
      v_c_str <- l_c[[i]]   # select the vector of state costs for the ith strategy
      a_A_tunnels_str <- l_a_A[[i]] # select the transition array for the ith strategy
      
      
      #### Array of state utilities and costs ####
      # Create transition matrices of state utilities and state costs for the ith strategy 
      m_u_str   <- matrix(v_u_str, nrow = n_states_tunnels, ncol = n_states_tunnels, byrow = T)
      m_c_str   <- matrix(v_c_str, nrow = n_states_tunnels, ncol = n_states_tunnels, byrow = T)
      # Expand the transition matrix of state utilities across cycles to form a transition array of state utilities
      a_R_u_str <- array(m_u_str, 
                         dim      = c(n_states_tunnels, n_states_tunnels, n_cycles + 1),
                         dimnames = list(v_names_states_tunnels, v_names_states_tunnels, 0:n_cycles))
      # Expand the transition matrix of state costs across cycles to form a transition array of state costs
      a_R_c_str <- array(m_c_str, 
                         dim      = c(n_states_tunnels, n_states_tunnels, n_cycles + 1),
                         dimnames = list(v_names_states_tunnels, v_names_states_tunnels, 0:n_cycles))
      
      #### Expected QALYs and Costs for all transitions per cycle ####
      # QALYs = life years x QoL
      # Note: all parameters are annual in our example. In case your own case example is different make sure you correctly apply .
      a_Y_c_str <- a_A_tunnels_str * a_R_c_str
      a_Y_u_str <- a_A_tunnels_str * a_R_u_str 
      
      #### Expected QALYs and Costs per cycle ####
      ## Vector of QALYs under 
      v_qaly_str <- apply(a_Y_u_str, 3, sum) # sum the proportion of the cohort across transitions 
      v_cost_str <- apply(a_Y_c_str, 3, sum) # sum the proportion of the cohort across transitions
      
      #### Discounted total expected QALYs and Costs per strategy and apply half-cycle correction if applicable ####
      ## QALYs
      v_tot_qaly[i] <- t(v_qaly_str) %*% (v_dwe * v_wcc)
      ## Costs
      v_tot_cost[i] <- t(v_cost_str) %*% (v_dwc * v_wcc)
    }
    
    ## Vector with discounted net monetary benefits (NMB)
    v_nmb <- v_tot_qaly * n_wtp - v_tot_cost
    
    ## data.frame with discounted costs, effectiveness and NMB
    df_ce <- data.frame(Strategy = v_names_str,
                        Cost     = v_tot_cost,
                        Effect   = v_tot_qaly,
                        NMB      = v_nmb)
    
    return(df_ce)
  }
  )
}
calculate_ce_out(l_params_all) 

#* Test function to generate PSA input dataset
generate_psa_params <- function(n_sim = 1000, seed = 071818){
  set.seed(seed) # set a seed to be able to reproduce the same results
  ## Parameters for multivariate lognormal distribution
  ## Create data.frame with PSA dataset
  
  df_psa <- data.frame(
    # Transition probabilities (per cycle)
    ## Standard of care 
    p_C_to_R = rbeta(n_sim, shape1 = 0.67, shape2 = 1), # probability of remision when you’re Cancer
    p_C_to_D = rbeta(n_sim, shape1 = 3.75, shape2 = 21.27), # probability of death when you are Cancer 
    p_R_to_D = rbeta(n_sim, shape1 = 23.7, shape2 =450), # probability of death when you are remision
    p_R_to_R = rbeta(n_sim, shape1 = 2.63, shape2 = 2.63), # probability of stay in remision
    p_RD_to_D = rbeta(n_sim, shape1 = 6, shape2= 14), # probability of death when you are recidive
    
    
    ## Innovative Therapie
    p_C_to_R2 = rbeta(n_sim, shape1 = 50, shape2 = 48.22), # probability of remision when you’re Cancer
    p_C_to_D2 = rbeta(n_sim, shape1 = 10, shape2 = 7.37), # probability of death when you are Cancer 
    p_R_to_D2 = rbeta(n_sim, shape1 = 2.5, shape2 = 471.5), # probability of death when you are remision
    p_R_to_R2 = rbeta(n_sim, shape1 = 25, shape2 = 19.75), # probability of stay in remision
    p_RD_to_D2 = rbeta(n_sim, shape1 = 0.75, shape2 = 19.25), # probability of death when you are recidive
    
    ## State rewards
    # Costs
    c_C = rgamma(n_sim, shape = 25.89,   scale = 154.44), # annual cost of being Cancer
    c_R = rgamma(n_sim, shape = 11.11,   scale = 90), # annual cost of being Remision
    c_RD = rgamma(n_sim, shape = 25,   scale = 200), # annual cost of being Recidive
    c_D = 0,     # annual cost of being dead
    c_C2 = rgamma(n_sim, shape = 25,   scale = 240), # annual cost of being Cancer
    c_R2 = rgamma(n_sim, shape = 11.11,   scale = 90), # annual cost of being Remision
    c_RD2 = rgamma(n_sim, shape = 25,   scale = 200), # annual cost of being Recidive
    c_D2 = 0,     # annual cost of being dead
    
    # Utilities
    u_C = rbeta(n_sim, shape1 = 2, shape2= 3),  # annual utility of being Cancer
    u_R = rbeta(n_sim, shape1 = 0.22, shape2 = 0.093), # annual utility of being Remision
    u_RD = rbeta(n_sim, shape1 = 7.61, shape2 = 14.13),  # annual utility of being Recidive
    u_D = 0,   # annual utility of being dead
    
    u_C2 = rbeta(n_sim, shape1 = 2, shape2 = 3),  # annual utility of being Cancer
    u_R2 = rbeta(n_sim, shape1 = 0.22, shape2 = 0.093), # annual utility of being Remision
    u_RD2 = rbeta(n_sim, shape1 = 7.61, shape2 = 14.13), # annual utility of being Recidive
    u_D2 = 0   # annual utility of being dead
  )
  return(df_psa)
}
generate_psa_params(10) # Function included in "R/Functions_cSTM_time_dep_state_residence.R"

## Generate PSA dataset ----
#* Number of simulations
n_sim <- 1000

#* Generate PSA input dataset
df_psa_input <- generate_psa_params (n_sim = n_sim)
#* First six observations
head(df_psa_input)

### Histogram of parameters ----
ggplot(melt(df_psa_input, variable.name = "Parameter"), aes(x = value)) +
  facet_wrap(~Parameter, scales = "free") +
  geom_histogram(aes(y = ..density..)) +
  ylab("") +
  theme_bw(base_size = 16) + 
  theme(axis.text = element_text(size = 6),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank())

## ------------------Run PSA--------------------
#* Initialize data.frames with PSA output 
#* data.frame of costs
df_c <- as.data.frame(matrix(0, 
                             nrow = n_sim,
                             ncol = n_str))
colnames(df_c) <- v_names_str
#* data.frame of effectiveness
df_e <- as.data.frame(matrix(0, 
                             nrow = n_sim,
                             ncol = n_str))
colnames(df_e) <- v_names_str

#* Conduct probabilistic sensitivity analysis
#* Run Markov model on each parameter set of PSA input dataset

update_param_list <- function(l_params_all, params_updated){
  
  if (typeof(params_updated)!="list"){
    params_updated <- split(unname(params_updated),names(params_updated)) #converte the named vector to a list
  }
  l_params_all <- modifyList(l_params_all, params_updated) #update the values
  return(l_params_all)
}
n_time_init_psa_series <- Sys.time()
for (i in 1:n_sim) {# i <- 1
  l_psa_input <- update_param_list(l_params_all, df_psa_input[i,])
  # Economics Measures
  l_out_ce_temp  <- calculate_ce_out(l_psa_input)
  df_c[i, ]  <- l_out_ce_temp$Cost  
  df_e[i, ]  <- l_out_ce_temp$Effect
  # Display simulation progress
  if (i/(n_sim/100) == round(i/(n_sim/100), 0)) { # display progress every 5%
    cat('\r', paste(i/n_sim * 100, "% done", sep = " "))
  }
}
n_time_end_psa_series <- Sys.time()
n_time_total_psa_series <- n_time_end_psa_series - n_time_init_psa_series
print(paste0("PSA with ", scales::comma(n_sim), " simulations run in series in ", 
             round(n_time_total_psa_series, 2), " ", 
             units(n_time_total_psa_series)))


## Visualize PSA results and CEA ----
### Create PSA object ----
#* Function included in "R/Functions.R" The latest version can be found in `dampack` package

make_psa_obj <- function(cost, effectiveness, parameters = NULL,
                         strategies = NULL, currency = "$", other_outcome = NULL) {
  
  # parameter names
  parnames <- names(parameters)
  
  # define psa as a named list
  psa_obj <- create_sa(parameters, parnames, effectiveness, strategies,
                       cost, currency, other_outcome)
  
  # give classes "psa" and "sa"
  class(psa_obj) <- c("psa", class(psa_obj))
  return(psa_obj)
}

check_psa_object <- function(psa) {
  if (!inherits(psa, "psa")) {
    stop(paste0("The psa results parameter must be an object of class `psa`.\n",
                "Please run the make_psa() function to create this object."))
  }
}

check_df_and_coerce <- function(obj) {
  obj_name <- deparse(substitute(obj))
  if (!inherits(obj, "data.frame")) {
    warning(paste0("\'", obj_name, "\'", " is not a data frame. coercing to data frame"))
    df <- as.data.frame(obj)
  } else {
    df <- as.data.frame(obj)
  }
  return(df)
}

create_sa <- function(parameters, parnames, effectiveness, strategies,
                      cost, currency, other_outcome) {
  # checks that each is a dataframe
  if (!is.null(cost)) {
    cost <- check_df_and_coerce(cost)
  }
  if (!is.null(other_outcome)) {
    other_outcome <- check_df_and_coerce(other_outcome)
  }
  if (!is.null(effectiveness)) {
    effectiveness <- check_df_and_coerce(effectiveness)
  }
  
  if (!is.null(parameters)) {
    parameters <- check_df_and_coerce(parameters)
  }
  
  ### argument checks and definitions of other variables ###
  
  # costs, effectiveness, and parameters have same number of rows
  n_sim_ls <- list(effectiveness, cost, parameters, other_outcome)
  if (length(unique(unlist(lapply(n_sim_ls[!unlist(lapply(n_sim_ls, is.null))], nrow)))) != 1) {
    stop("Among those provided, the cost, effectiveness, parameter,
         and other_outcome dataframes must all have the same number of rows.")
  }
  
  # define n_sim
  n_sim <- unique(unlist(lapply(n_sim_ls[!unlist(lapply(n_sim_ls, is.null))], nrow)))
  
  # costs and effectiveness have same number of columns (strategies)
  n_strategies_ls <- list(effectiveness, cost, other_outcome)
  if (length(unique(unlist(lapply(n_strategies_ls[!unlist(lapply(n_strategies_ls, is.null))], ncol)))) != 1) {
    stop("Among those provided, the cost, effectiveness,
         and other_outcome dataframes must all have the same number of columns.")
  }
  
  # define n_strategies
  n_strategies <- unique(unlist(lapply(n_strategies_ls[!unlist(lapply(n_strategies_ls, is.null))], ncol)))
  # If the strategy names are not provided, generate a generic vector
  # with strategy names
  if (is.null(strategies)) {
    strategies <- paste(rep("Strategy_", n_strategies), seq(1, n_strategies), sep = "")
  } else {
    # correct strategy names. they are used as data.frame column names and in lm()
    # so they need to be syntactically valid
    
    new_strategies <- make.names(strategies, unique = TRUE) 
    # write warning to console, so user knows that strategy name was changed
    for (i in 1:n_strategies) {
      old_strat <- strategies[i]
      new_strat <- new_strategies[i]
      if (new_strat != old_strat) {
        warning(paste0("strategy name '", old_strat, "' was converted to '", new_strat,
                       "' for compatibility. See ?make.names"), call. = FALSE)
      }
    }
    # update strategies
    strategies <- new_strategies
    
    # make sure strategies is the same length as the number of columns
    if (n_strategies != length(strategies)) {
      stop(
        paste0("The number of columns in the cost and effectiveness",
               "matrices is different from the number of strategies provided"))
    }
  }
  
  
  # define cost and effectiveness column names using strategies
  if (!is.null(cost)) {
    names(cost) <- strategies
  }
  if (!is.null(effectiveness)) {
    names(effectiveness) <- strategies
  }
  
  # define sa as a named list
  sa <- list("n_strategies" = n_strategies,
             "strategies" = strategies,
             "n_sim" = n_sim,
             "cost" = cost,
             "effectiveness" = effectiveness,
             "other_outcome" = other_outcome,
             "parameters" = parameters,
             "parnames" = parnames,
             "currency" = currency)
  class(sa) <- "sa"
  return(sa)
}

l_psa <- make_psa_obj(cost = df_c, 
                      effectiveness = df_e, 
                      parameters = df_psa_input, 
                      strategies = v_names_str)
l_psa$strategies <- v_names_str
colnames(l_psa$effectiveness) <- v_names_str
colnames(l_psa$cost) <- v_names_str

#* Vector with willingness-to-pay (WTP) thresholds.
v_wtp <- seq(0, 60000, by = 5000)
### Cost-Effectiveness Scatter plot ----
txtsize <- 13
#* Function included in "R/Functions.R"; depends on `tidyr` and `ellipse` packages.
#* The latest version can be found in `dampack` package

add_common_aes <- function(gplot, txtsize, scale_name = waiver(),
                           col = c("none", "full", "bw"),
                           col_aes = c("fill", "color"),
                           lval = 50,
                           greystart = 0.2,
                           greyend = 0.8,
                           continuous = c("none", "x", "y"),
                           n_x_ticks = 6,
                           n_y_ticks = 6,
                           xbreaks = NULL,
                           ybreaks = NULL,
                           xlim = NULL,
                           ylim = NULL,
                           xtrans = "identity",
                           ytrans = "identity",
                           xexpand = waiver(),
                           yexpand = waiver(),
                           facet_lab_txtsize = NULL,
                           ...) {
  p <- gplot +
    theme_bw() +
    theme(legend.title = element_text(size = txtsize),
          legend.text = element_text(size = txtsize - 3),
          title = element_text(face = "bold", size = (txtsize + 2)),
          axis.title.x = element_text(face = "bold", size = txtsize - 1),
          axis.title.y = element_text(face = "bold", size = txtsize - 1),
          axis.text.y = element_text(size = txtsize - 2),
          axis.text.x = element_text(size = txtsize - 2),
          strip.text.x = element_text(size = facet_lab_txtsize),
          strip.text.y = element_text(size = facet_lab_txtsize))
  
  col <- match.arg(col)
  col_aes <- match.arg(col_aes, several.ok = TRUE)
  if (col == "full") {
    if ("color" %in% col_aes) {
      p <- p +
        scale_color_discrete(name = scale_name, l = lval,
                             aesthetics = "color",
                             drop = FALSE)
    }
    if ("fill" %in% col_aes) {
      p <- p +
        scale_fill_discrete(name = scale_name, l = lval,
                            aesthetics = "fill",
                            drop = FALSE)
    }
  }
  if (col == "bw") {
    if ("color" %in% col_aes) {
      p <- p +
        scale_color_grey(name = scale_name, start = greystart, end = greyend,
                         aesthetics = "color",
                         drop = FALSE)
    }
    if ("fill" %in% col_aes) {
      p <- p +
        scale_fill_grey(name = scale_name, start = greystart, end = greyend,
                        aesthetics = "fill",
                        drop = FALSE)
    }
  }
  
  # axes and axis ticks
  continuous <- match.arg(continuous, several.ok = TRUE)
  
  if ("x" %in% continuous) {
    if (!is.null(xbreaks)) {
      xb <- xbreaks
    } else {
      xb <- number_ticks(n_x_ticks)
    }
    p <- p +
      scale_x_continuous(breaks = xb,
                         labels = labfun,
                         limits = xlim,
                         trans = xtrans,
                         expand = xexpand)
  }
  if ("y" %in% continuous) {
    if (!is.null(ybreaks)) {
      yb <- ybreaks
    } else {
      yb <- number_ticks(n_y_ticks)
    }
    p <- p +
      scale_y_continuous(breaks = yb,
                         labels = labfun,
                         limits = ylim,
                         trans = ytrans,
                         expand = yexpand)
  }
  return(p)
}

plot.psa <- function(x,
                     center = TRUE, ellipse = TRUE,
                     alpha = 0.2, txtsize = 12, col = c("full", "bw"),
                     n_x_ticks = 6, n_y_ticks = 6,
                     xbreaks = NULL,
                     ybreaks = NULL,
                     xlim = NULL,
                     ylim = NULL,
                     ...) {
  
  effectiveness <- x$effectiveness
  cost <- x$cost
  strategies <- x$strategies
  currency <- x$currency
  
  # expect that effectiveness and costs have strategy column names
  # removes confusing 'No id variables; using all as measure variables'
  df_cost <- suppressMessages(
    pivot_longer(cost,
                 everything(),
                 names_to = "Strategy",
                 values_to = "Cost")
  )
  df_effect <- suppressMessages(
    pivot_longer(effectiveness,
                 cols = everything(),
                 names_to = "Strategy",
                 values_to = "Effectiveness")
  )
  ce_df <- data.frame("Strategy" = df_cost$Strategy,
                      "Cost" = df_cost$Cost,
                      "Effectiveness" = df_effect$Effectiveness)
  
  # make strategies in psa object into ordered factors
  ce_df$Strategy <- factor(ce_df$Strategy, levels = strategies, ordered = TRUE)
  
  psa_plot <- ggplot(ce_df, aes_string(x = "Effectiveness", y = "Cost", color = "Strategy")) +
    geom_point(size = 0.7, alpha = alpha, shape = 21) +
    ylab(paste("Cost (", currency, ")", sep = ""))
  
  # define strategy-specific means for the center of the ellipse
  if (center) {
    strat_means <- ce_df %>%
      group_by(.data$Strategy) %>%
      summarize(Cost.mean = mean(.data$Cost),
                Eff.mean = mean(.data$Effectiveness))
    # make strategies in psa object into ordered factors
    strat_means$Strategy <- factor(strat_means$Strategy, levels = strategies, ordered = TRUE)
    psa_plot <- psa_plot +
      geom_point(data = strat_means,
                 aes_string(x = "Eff.mean", y = "Cost.mean", fill = "Strategy"),
                 size = 8, shape = 21, color = "black")
  }
  
  if (ellipse) {
    # make points for ellipse plotting
    df_list_ell <- lapply(strategies, function(s) {
      strat_specific_df <- ce_df[ce_df$Strategy == s, ]
      els <-  with(strat_specific_df,
                   ellipse::ellipse(cor(Effectiveness, Cost),
                                    scale = c(sd(Effectiveness), sd(Cost)),
                                    centre = c(mean(Effectiveness), mean(Cost))))
      data.frame(els, group = s, stringsAsFactors = FALSE)
    })
    df_ell <- bind_rows(df_list_ell)
    # draw ellipse lines
    psa_plot <- psa_plot + geom_path(data = df_ell,
                                     aes_string(x = "x", y = "y", colour = "group"),
                                     size = 1, linetype = 2, alpha = 1)
  }
  
  # add common theme
  col <- match.arg(col)
  add_common_aes(psa_plot, txtsize, col = col, col_aes = c("color", "fill"),
                 continuous = c("x", "y"),
                 n_x_ticks = n_x_ticks, n_y_ticks = n_y_ticks,
                 xbreaks = xbreaks, ybreaks = ybreaks,
                 xlim = xlim, ylim = ylim)
}
number_ticks <- function(n) {
  function(limits) {
    pretty(limits, n + 1)
  }
}
labfun <- function(x) {
  if (any(x > 999, na.rm = TRUE)) {
    scales::comma(x)
  } else {
    x
  }
}
gg_scattter <- plot.psa(l_psa, txtsize = txtsize) +
  ggthemes::scale_color_colorblind() +
  ggthemes::scale_fill_colorblind() +
  scale_y_continuous("Cost (Thousand $)", 
                     breaks = number_ticks(10), limits = c(-5000,40000),
                     labels = function(x) x/1000) +
  xlab("Effectiveness (QALYs)") +
  guides(col = guide_legend(nrow = 2)) +
  theme(legend.position = "bottom")+
  geom_abline(intercept = 0, slope = 20000) +# willingness-to-pay threshold
  geom_hline(yintercept = 0)+# willingness-to-pay threshold
  geom_vline(xintercept = 0)
gg_scattter +theme_classic()

### Incremental cost-effectiveness ratios (ICERs) with probabilistic output ----
#* Compute expected costs and effects for each strategy from the PSA
#* Function included in "R/Functions.R". The latest version can be found in `dampack` package
summary.psa <- function(object, calc_sds = FALSE, ...) {
  
  mean_cost <- colMeans(object$cost)
  mean_effect <- colMeans(object$effectiveness)
  strat <- object$strategies
  sum_psa <- data.frame("Strategy" = strat,
                        "meanCost" = mean_cost,
                        "meanEffect" = mean_effect,
                        stringsAsFactors = FALSE)
  if (calc_sds) {
    sd_cost <- apply(object$cost, 2, sd)
    sd_effect <- apply(object$effectiveness, 2, sd)
    sum_psa[, "sdCost"] <- sd_cost
    sum_psa[, "sdEffect"] <- sd_effect
  }
  rownames(sum_psa) <- seq_len(nrow(sum_psa))
  sum_psa
}
df_out_ce_psa <- summary(l_psa)

#* Function included in "R/Functions.R"; depends on the `dplyr` package
#* The latest version can be found in `dampack` package
calculate_icers <- function(cost, effect, strategies) {
  # checks on input
  n_cost <- length(cost)
  n_eff <- length(effect)
  n_strat <- length(strategies)
  if (n_cost != n_eff | n_eff != n_strat) {
    stop("cost, effect, and strategies must all be vectors of the same length", call. = FALSE)
  }
  
  # coerce to character, in case they are provided as numeric
  char_strat <- as.character(strategies)
  
  # create data frame to hold data
  df <- data.frame("Strategy" = char_strat,
                   "Cost" = cost,
                   "Effect" = effect,
                   stringsAsFactors = FALSE)
  nstrat <- nrow(df)
  
  # if only one strategy was provided, return df with NAs for incremental
  if (nstrat == 1) {
    df[, c("ICER", "Inc_Cost", "Inc_Effect")] <- NA
    return(df)
  }
  
  # three statuses: dominated, extended dominated, and non-dominated
  d <- NULL
  
  # detect dominated strategies
  # dominated strategies have a higher cost and lower effect
  df <- df %>%
    arrange(.data$Cost, desc(.data$Effect))
  
  # iterate over strategies and detect (strongly) dominated strategies
  # those with higher cost and equal or lower effect
  for (i in 1:(nstrat - 1)) {
    ith_effect <- df[i, "Effect"]
    for (j in (i + 1):nstrat) {
      jth_effect <- df[j, "Effect"]
      if (jth_effect <= ith_effect) {
        # append dominated strategies to vector
        d <- c(d, df[j, "Strategy"])
      }
    }
  }
  
  
  # this needs to be repeated until there are no more ED strategies
  ed <- vector()
  continue <- TRUE  # ensure that the loop is run at least once
  while (continue) {
    # vector of all dominated strategies (strong or weak)
    dom <- union(d, ed)
    
    # strategies declared to be non-dominated at this point
    nd <- setdiff(strategies, dom)
    
    # compute icers for nd strategies
    nd_df <- df[df$Strategy %in% nd, ] %>%
      compute_icers()
    
    # number non-d
    n_non_d <- nrow(nd_df)
    
    # if only two strategies left, we're done
    if (n_non_d <= 2) {
      break
    }
    
    # strategy identifiers for non-d
    nd_strat <- nd_df$Strategy
    
    # now, go through non-d strategies and detect any
    # with higher ICER than following strategy
    ## keep track of whether any ED strategies are picked up
    # if not, we're done - exit the loop
    new_ed <- 0
    for (i in 2:(n_non_d - 1)) {
      if (nd_df[i, "ICER"] > nd_df[i + 1, "ICER"]) {
        ed <- c(ed, nd_strat[i])
        new_ed <- new_ed + 1
      }
    }
    if (new_ed == 0) {
      continue <- FALSE
    }
  }
  
  # recompute icers without weakly dominated strategies
  nd_df_icers <- nd_df[!(nd_df$Strategy %in% dom), ] %>%
    mutate(Status = "ND") %>%
    compute_icers()
  
  # dominated and weakly dominated
  d_df <- df[df$Strategy %in% d, ] %>%
    mutate(ICER = NA, Status = "D")
  
  ed_df <- df[df$Strategy %in% ed, ] %>%
    mutate(ICER = NA, Status = "ED")
  
  # when combining, sort so we have ref,ND,ED,D
  results <- bind_rows(d_df, ed_df, nd_df_icers) %>%
    arrange(desc(.data$Status), .data$Cost, desc(.data$Effect))
  
  # re-arrange columns
  results <- results %>%
    select(.data$Strategy, .data$Cost, .data$Effect,
           .data$Inc_Cost, .data$Inc_Effect, .data$ICER, .data$Status)
  
  # declare class of results
  class(results) <- c("icers", "data.frame")
  return(results)
}

df_cea_psa <- calculate_icers(cost = df_out_ce_psa$meanCost, 
                              effect = df_out_ce_psa$meanEffect,
                              strategies = df_out_ce_psa$Strategy)
df_cea_psa

### Plot cost-effectiveness frontier**** (Frontière d'efficience)*** with probabilistic output ----
#* Function included in "R/Functions.R"; depends on the `ggplot2`  and `ggrepel` packages.
#* The latest version can be found in `dampack` package

plot.icers <- function(x,
                       txtsize = 12,
                       currency = "$",
                       effect_units = "QALYs",
                       label = c("frontier", "all", "none"),
                       label_max_char = NULL,
                       plot_frontier_only = FALSE,
                       alpha = 1,
                       n_x_ticks = 6,
                       n_y_ticks = 6,
                       xbreaks = NULL,
                       ybreaks = NULL,
                       xlim = NULL,
                       ylim = NULL,
                       xexpand = expansion(0.1),
                       yexpand = expansion(0.1),
                       max.iter = 20000,
                       ...) {
  if (ncol(x) > 7) {
    # reformat icers class object if uncertainty bounds are present
    x <- x %>%
      select(.data$Strategy, .data$Cost, .data$Effect,
             .data$Inc_Cost, .data$Inc_Effect,
             .data$ICER, .data$Status)
  }
  
  # type checking
  label <- match.arg(label)
  
  # this is so non-dominated strategies are plotted last (on top)
  x <- arrange(x, .data$Status)
  
  # change status text in data frame for plotting
  d_name <- "Dominated"
  ed_name <- "Weakly Dominated"
  nd_name <- "Efficient Frontier"
  
  status_expand <- c("D" = d_name, "ED" = ed_name,
                     "ND" = nd_name, "ref" = nd_name)
  x$Status <- factor(status_expand[x$Status], ordered = FALSE,
                     levels = c(d_name, ed_name, nd_name))
  
  # linetype
  plot_lines <- c("Dominated" = "blank",
                  "Weakly Dominated" = "blank",
                  "Efficient Frontier" = "solid")
  
  # names to refer to in aes_
  stat_name <- "Status"
  strat_name <- "Strategy"
  eff_name <- "Effect"
  cost_name <- "Cost"
  
  # frontier only
  if (plot_frontier_only) {
    plt_data <- x[x$Status == nd_name, ]
  } else {
    plt_data <- x
  }
  
  # make plot
  icer_plot <- ggplot(plt_data, aes_(x = as.name(eff_name), y = as.name(cost_name),
                                     shape = as.name(stat_name))) +
    geom_point(alpha = alpha, size = 2) +
    geom_line(aes_(linetype = as.name(stat_name), group = as.name(stat_name))) +
    scale_linetype_manual(name = NULL, values = plot_lines) +
    scale_shape_discrete(name = NULL) +
    labs(x = paste0("Effect (", effect_units, ")"),
         y = paste0("Cost (", currency, ")"))
  
  icer_plot <- add_common_aes(icer_plot, txtsize, col = "none",
                              continuous = c("x", "y"),
                              n_x_ticks = n_x_ticks, n_y_ticks = n_y_ticks,
                              xbreaks = xbreaks, ybreaks = ybreaks,
                              xlim = xlim, ylim = ylim,
                              xexpand = xexpand, yexpand = yexpand)
  
  # labeling
  if (label != "none") {
    if (!is.null(label_max_char)) {
      plt_data[, strat_name] <- str_sub(plt_data[, strat_name],
                                        start = 1L, end = label_max_char)
    }
    if (label == "all") {
      lab_data <- plt_data
    }
    if (label == "frontier") {
      lab_data <- plt_data[plt_data$Status == nd_name, ]
    }
    
    icer_plot <- icer_plot +
      ggrepel::geom_label_repel(data = lab_data,
                                aes_(label = as.name(strat_name)),
                                size = 3,
                                show.legend = FALSE,
                                max.iter = max.iter,
                                direction = "both")
  }
  return(icer_plot)
}


plot.icers(df_cea_psa, label = "all", txtsize = txtsize) +
  expand_limits(x = max(table_cea$QALYs) + 0.1) +
  theme(legend.position = c(0.8, 0.2))

## Cost-effectiveness acceptability curves (CEACs) and frontier (CEAF) ---
#* Functions included in "R/Functions.R". The latest versions can be found in `dampack` package
calculate_outcome <- function(outcome = c("nhb", "nmb", "eff", "cost", "nhb_loss",
                                          "nmb_loss", "nhb_loss_voi", "nmb_loss_voi"),
                              cost, effect, wtp) {
  outcome <- match.arg(outcome)
  n_sim <- nrow(cost)
  if (outcome == "eff") {
    y <- effect
  } else if (outcome == "cost") {
    y <- cost
  } else {
    if (is.null(wtp)) {
      # the call. = FALSE makes the error message more clear
      stop("wtp must be provided for NHB and NMB",  call. = FALSE)
    }
    if (is.null(cost)) {
      stop("must provide cost for NHB and NMB.",  call. = FALSE)
    }
    if (outcome == "nhb") {
      y <- effect - cost / wtp
    }
    if (outcome == "nmb") {
      y <- effect * wtp - cost
    }
    if (outcome == "nhb_loss" | outcome == "nmb_loss") {
      if (outcome == "nhb_loss") {
        net_outcome <- "nhb"
      }
      if (outcome == "nmb_loss") {
        net_outcome <- "nmb"
      }
      netben <- calculate_outcome(net_outcome, cost, effect, wtp)
      max_str_rowwise <- max.col(netben)
      y <-  netben[cbind(1:n_sim, max_str_rowwise)] - netben
    }
    if (outcome == "nhb_loss_voi" | outcome == "nmb_loss_voi") {
      if (outcome == "nhb_loss_voi") {
        net_outcome <- "nhb"
      }
      if (outcome == "nmb_loss_voi") {
        net_outcome <- "nmb"
      }
      netben <- calculate_outcome(net_outcome, cost, effect, wtp)
      max_str <- which.max(colMeans(netben))
      y <- netben - netben[cbind(1:n_sim), max_str]
    }
  }
  return(y)
}

ceac <- function(wtp, psa) {
  # check that psa has class 'psa'
  check_psa_object(psa)
  
  # define needed variables
  strategies <- psa$strategies
  n_strategies <- psa$n_strategies
  effectiveness <- psa$effectiveness
  cost <- psa$cost
  n_sim <- psa$n_sim
  
  # number of willingness to pay thresholds
  n_wtps <- length(wtp)
  
  # matrix to store probability optimal for each strategy
  cea <- matrix(0, nrow = n_wtps, ncol = n_strategies)
  colnames(cea) <- strategies
  
  # vector to store strategy at the cost-effectiveness acceptability frontier
  frontv <- rep(0, n_wtps)
  
  for (l in 1:n_wtps) {
    # calculate net monetary benefit at wtp[l]
    lth_wtp <- wtp[l]
    nmb <-  calculate_outcome("nmb", cost, effectiveness, lth_wtp)
    
    # find the distribution of optimal strategies
    max.nmb <- max.col(nmb)
    opt <- table(max.nmb)
    cea[l, as.numeric(names(opt))] <- opt / n_sim
    
    # calculate point on CEAF
    # the strategy with the highest expected nmb
    frontv[l] <- which.max(colMeans(nmb))
  }
  
  # make cea df
  cea_df <- data.frame(wtp, cea, strategies[frontv],
                       stringsAsFactors = FALSE)
  colnames(cea_df) <- c("WTP", strategies, "fstrat")
  
  # Reformat df to long format
  ceac <- tidyr::pivot_longer(
    data = cea_df,
    cols = !c("WTP", "fstrat"),
    names_to = "Strategy",
    values_to = "Proportion"
  )
  
  # boolean for on frontier or not
  ceac$On_Frontier <- (ceac$fstrat == ceac$Strategy)
  
  # drop fstrat column
  ceac$fstrat <- NULL
  
  # order by WTP
  ceac <- ceac[order(ceac$WTP), ]
  
  # remove rownames
  rownames(ceac) <- NULL
  
  # make strategies in ceac object into ordered factors
  ceac$Strategy <- factor(ceac$Strategy, levels = strategies, ordered = TRUE)
  
  # define classes
  # defining data.frame as well allows the object to use print.data.frame, for example
  class(ceac) <- c("ceac", "data.frame")
  
  return(ceac)
}


ceac_obj <- ceac(wtp = v_wtp, psa = l_psa)
#* Regions of highest probability of cost-effectiveness for each strategy
plot.ceac <- function(x,
                      frontier = TRUE,
                      points = TRUE,
                      currency = "$",
                      min_prob = 0,
                      txtsize = 12,
                      n_x_ticks = 10,
                      n_y_ticks = 8,
                      xbreaks = NULL,
                      ybreaks = NULL,
                      ylim = NULL,
                      xlim = c(0, NA),
                      col = c("full", "bw"),
                      ...) {
  wtp_name <- "WTP"
  prop_name <- "Proportion"
  strat_name <- "Strategy"
  x$WTP_thou <- x[, wtp_name] / 1000
  
  # removing strategies with probabilities always below `min_prob`
  # get group-wise max probability
  if (min_prob > 0) {
    max_prob <- x %>%
      group_by(.data$Strategy) %>%
      summarize(maxpr = max(.data$Proportion)) %>%
      filter(.data$maxpr >= min_prob)
    strat_to_keep <- max_prob$Strategy
    if (length(strat_to_keep) == 0) {
      stop(
        paste("no strategies remaining. you may want to lower your min_prob value (currently ",
              min_prob, ")", sep = "")
      )
    }
    # report filtered out strategies
    old_strat <- unique(x$Strategy)
    diff_strat <- setdiff(old_strat, strat_to_keep)
    n_diff_strat <- length(diff_strat)
    if (n_diff_strat > 0) {
      # report strategies filtered out
      cat("filtered out ", n_diff_strat, " strategies with max prob below ", min_prob, ":\n",
          paste(diff_strat, collapse = ","), "\n", sep = "")
      
      # report if any filtered strategies are on the frontier
      df_filt <- filter(x, .data$Strategy %in% diff_strat & .data$On_Frontier)
      if (nrow(df_filt) > 0) {
        cat(paste0("WARNING - some strategies that were filtered out are on the frontier:\n",
                   paste(unique(df_filt$Strategy), collapse = ","), "\n"))
      }
    }
    
    # filter dataframe
    x <- filter(x, .data$Strategy %in% strat_to_keep)
  }
  
  # Drop unused strategy names
  x$Strategy <- droplevels(x$Strategy)
  
  p <- ggplot(data = x, aes_(x = as.name("WTP_thou"),
                             y = as.name(prop_name),
                             color = as.name(strat_name))) +
    geom_line() +
    xlab(paste("Willingness to Pay (Thousand ", currency, " / QALY)", sep = "")) +
    ylab("Pr Cost-Effective")
  
  if (points) {
    p <- p + geom_point(aes_(color = as.name(strat_name)))
  }
  
  if (frontier) {
    front <- x[x$On_Frontier, ]
    p <- p + geom_point(data = front, aes_(x = as.name("WTP_thou"),
                                           y = as.name(prop_name),
                                           shape = as.name("On_Frontier")),
                        size = 3, stroke = 1, color = "black") +
      scale_shape_manual(name = NULL, values = 0, labels = "Frontier") +
      guides(color = guide_legend(order = 1),
             shape = guide_legend(order = 2))
  }
  col <- match.arg(col)
  add_common_aes(p, txtsize, col = col, col_aes = "color",
                 continuous = c("x", "y"), n_x_ticks = n_x_ticks, n_y_ticks = n_y_ticks,
                 xbreaks = xbreaks, ybreaks = ybreaks,
                 ylim = ylim, xlim = xlim)
}


summary(ceac_obj)
#* CEAC & CEAF plot
gg_ceac <- plot.ceac(ceac_obj, txtsize = txtsize, xlim = c(0, NA), n_x_ticks = 14) +
  ggthemes::scale_color_colorblind() +
  ggthemes::scale_fill_colorblind() +
  theme(legend.position = c(0.8, 0.48))
gg_ceac

## Expected Loss Curves (ELCs) ----
#* Function included in "R/Functions.R".The latest version can be found in `dampack` package
calc_exp_loss <- function(psa, wtp) {
  check_psa_object(psa)
  cost <- psa$cost
  effectiveness <- psa$effectiveness
  strategies <- psa$strategies
  n_str  <- psa$n_strategies
  exp_loss <- matrix(0, nrow = length(wtp), ncol = n_str)
  for (i in seq_len(length(wtp))) {
    ith_wtp <- wtp[i]
    loss <- calculate_outcome("nmb_loss", cost, effectiveness, ith_wtp)
    exp_loss[i, ] <- colMeans(loss)
  }
  # optimal strategy based on lowest expected loss (max of negative expected loss)
  # this was done because min.col isn't a function
  optimal_str <- max.col(-exp_loss)
  
  # Format expected loss for plotting
  exp_loss_df <- data.frame(wtp, exp_loss, strategies[optimal_str])
  colnames(exp_loss_df) <- c("WTP", strategies, "fstrat")
  
  # Reformat df to long format
  exp_loss_df_melt <- tidyr::pivot_longer(
    data = exp_loss_df,
    cols = !c("WTP", "fstrat"),
    names_to = "Strategy",
    values_to = "Expected_Loss"
  )
  
  # boolean for on frontier or not
  exp_loss_df_melt$On_Frontier <- (exp_loss_df_melt$fstrat == exp_loss_df_melt$Strategy)
  
  # drop fstrat column
  exp_loss_df_melt$fstrat <- NULL
  
  # order by WTP
  exp_loss_df_melt <- exp_loss_df_melt[order(exp_loss_df_melt$WTP), ]
  
  # remove rownames
  rownames(exp_loss_df_melt) <- NULL
  
  # make strategies in exp_loss object into ordered factors
  exp_loss_df_melt$Strategy <- factor(exp_loss_df_melt$Strategy, levels = strategies, ordered = TRUE)
  
  class(exp_loss_df_melt) <- c("exp_loss", "data.frame")
  return(exp_loss_df_melt)
}


elc_obj <- calc_exp_loss(wtp = v_wtp, psa = l_psa)
elc_obj

#* ELC plot
plot.exp_loss <- function(x,
                          log_y = TRUE,
                          frontier = TRUE,
                          points = TRUE,
                          lsize = 1,
                          txtsize = 12,
                          currency = "$",
                          effect_units = "QALY",
                          n_y_ticks = 8,
                          n_x_ticks = 20,
                          xbreaks = NULL,
                          ybreaks = NULL,
                          xlim = c(0, NA),
                          ylim = NULL,
                          col = c("full", "bw"),
                          ...) {
  wtp_name <- "WTP_thou"
  loss_name <- "Expected_Loss"
  strat_name <- "Strategy"
  x[, wtp_name] <- x$WTP / 1000
  
  # split into on frontier and not on frontier
  nofront <- x
  front <- x[x$On_Frontier, ]
  
  # Drop unused levels from strategy names
  nofront$Strategy <- droplevels(nofront$Strategy)
  front$Strategy <- droplevels(front$Strategy)
  # formatting if logging the y axis
  if (log_y) {
    tr <- "log10"
  } else {
    tr <- "identity"
  }
  
  p <- ggplot(data = nofront, aes_(x = as.name(wtp_name),
                                   y = as.name(loss_name))) +
    xlab(paste0("Willingness to Pay (Thousand ", currency, "/", effect_units, ")")) +
    ylab(paste0("Expected Loss (", currency, ")"))
  
  # color
  col <- match.arg(col)
  ## change linetype too if color is black and white
  if (col == "full") {
    if (points) {
      p <- p + geom_point(aes_(color = as.name(strat_name)))
    }
    p <- p +
      geom_line(size = lsize, aes_(color = as.name(strat_name)))
    
  }
  if (col == "bw") {
    if (points) {
      p <- p + geom_point()
    }
    p <- p +
      geom_line(aes_(linetype = as.name(strat_name)))
  }
  
  p <- add_common_aes(p, txtsize, col = col, col_aes = c("color", "line"),
                      continuous = c("x", "y"),
                      n_x_ticks = n_x_ticks, n_y_ticks = n_y_ticks,
                      xbreaks = xbreaks, ybreaks = ybreaks,
                      xlim = xlim, ylim = ylim,
                      ytrans = tr)
  if (frontier) {
    p <- p + geom_point(data = front, aes_(x = as.name(wtp_name),
                                           y = as.name(loss_name),
                                           shape = as.name("On_Frontier")),
                        size = 3, stroke = 1, color = "black") +
      scale_shape_manual(name = NULL, values = 0, labels = "Frontier & EVPI") +
      guides(color = guide_legend(order = 1),
             linetype = guide_legend(order = 1),
             shape = guide_legend(order = 2))
  }
  return(p)
}

gg_elc <- plot.exp_loss(elc_obj, log_y = FALSE, 
                        txtsize = txtsize, xlim = c(0, NA), n_x_ticks = 14,
                        col = "full") +
  ggthemes::scale_color_colorblind() +
  ggthemes::scale_fill_colorblind() +
  # geom_point(aes(shape = as.name("Strategy"))) +
  scale_y_continuous("Expected Loss (Thousand $)", 
                     breaks = number_ticks(10),
                     labels = function(x) x/1000) +
  theme(legend.position = c(0.4, 0.7),)
gg_elc

##**************** Expected value of perfect information (EVPI)***********************
#* Function included in "R/Functions.R". The latest version can be found in `dampack` package
calc_evpi <- function(psa, wtp, pop = 1) {
  check_psa_object(psa)
  cost <- psa$cost
  effectiveness <- psa$effectiveness
  if (ncol(effectiveness) < 2) {
    stop("You need at least two different strategies to compute EVPI.")
  }
  # number of wtp thresholds
  n_wtps <- length(wtp)
  # vector to store evpi
  evpi <- rep(0, n_wtps)
  # Estimate the Loss matrix and EVPI at each WTP threshold
  for (l in 1:n_wtps) {
    ## Calculate the opportunity loss from choosing d.star for each strategy
    loss <- calculate_outcome("nmb_loss", cost, effectiveness, wtp[l])
    
    ## Compute EVPI
    evpi[l] <- min(apply(loss, 2, mean)) * pop
  }
  
  # Data frame to store EVPI for each WTP threshold
  df_evpi <- data.frame("WTP" = wtp, "EVPI" = evpi)
  
  # declare class as both evpi (plotting) and data.frame (printing)
  class(df_evpi) <- c("evpi", "data.frame")
  return(df_evpi)
}

evpi <- calc_evpi(wtp = v_wtp, psa = l_psa)
#* EVPI plot
plot.evpi <- function(x,
                      txtsize = 12,
                      currency = "$",
                      effect_units = "QALY",
                      n_y_ticks = 8,
                      n_x_ticks = 20,
                      xbreaks = NULL,
                      ybreaks = NULL,
                      xlim = c(0, NA),
                      ylim = NULL,
                      ...) {
  x$WTP_thou <- x$WTP / 1000
  g <- ggplot(data = x,
              aes_(x = as.name("WTP_thou"), y = as.name("EVPI"))) +
    geom_line() +
    xlab(paste("Willingness to Pay (Thousand ", currency, "/", effect_units, ")", sep = "")) +
    ylab(paste("EVPI (", currency, ")", sep = ""))
  add_common_aes(g, txtsize, continuous = c("x", "y"),
                 n_x_ticks = n_x_ticks, n_y_ticks = n_y_ticks,
                 xbreaks = xbreaks, ybreaks = ybreaks,
                 xlim = xlim, ylim = ylim)
}
gg_evpi <- plot.evpi(evpi, effect_units = "QALY", 
                     txtsize = txtsize, xlim = c(0, NA), n_x_ticks = 14) +
  scale_y_continuous("EVPI (Thousand $)", 
                     breaks = number_ticks(10),
                     labels = function(x) x/1000)
gg_evpi



