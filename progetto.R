library(dplyr)
library(tidyr)
library(ggplot2)
library(forecast)

#define params
provat = 300
m=1  # number di ar
r=3 # number di MS
#example transition matrix 
P = matrix(c(0.9, 0.05,0.05 , 0.05 , 
             0.9, 0.05 , 0.05, 0.05, 0.9), nrow= r ,ncol = r)


# Function MC chain -------------------------------------------------------

# We sample from r_in-states markov chain with transition probability Prob
# and t_in number of samples

Mc <- function(t_in, r_in , Prob  ){
  S <- rep(NA, t_in)
  S[1] <- sample(1:r_in,size= 1)
  
  for (j in (1:(t_in-1))){
    #samples each time 1 element from 1 to 3 
    #with the probability given from the previous stage
    S[j+1] <- sample( 1:r_in, size =1  , prob = Prob[ , S[j]], replace = T)
  }
  S
}

Mc(provat, r , P )

# Function DPG ------------------------------------------------------------

# We implement the data generating process MSAR(r_in , m_in)

r<-3
mu_1 = c(1,3,6)
phi_1 = matrix(c(0.3 , 0.6 ,0.4 ) ,nrow =m  ,ncol =r   )
sigma_1 <- c(1, sqrt(1.5),sqrt(1.5))
  
DGP <- function( t_in , r_in , Prob  , m_in ,mu , phi, sigma_in, burn_in=50 ){
  if (length(mu) != r_in | length(sigma_in) != r_in){  
    stop("il vettore di param non è della stessa lunghezza")
  }
  #set the noise with the same variance 
  TT = t_in + burn_in
  noise = rnorm(TT, 0 , 1 )  
  #create the markov chain 
  MC <- Mc( TT, r_in , Prob)
  MSAR <- rep(NA, n = length( MC))
  MSAR[1:m_in] <- mu[MC[1:m_in]] + noise[1:m_in ]*sigma_in[MC[1:m_in]]
  
  for (tt in ((m_in+1):TT)){
    s <- MC[tt]
    y_lags <- MSAR[(tt - m_in):(tt - 1L)]
    centering <-mu[MC[(tt - m_in):(tt - 1L)]]
    MSAR[tt] <- mu[s] + sum(phi[, s] * (y_lags - centering)) + noise[tt]*sigma_in[MC[tt]]
  }
  keep <- (burn_in+1):TT
  list(y = MSAR[keep], states = MC[keep])
}



# Visualization of the MS-AR process --------------------------------------
provat = 400
r = 2
m = 1
mu2 = c(0,1)
mu2_2 <- c(0,3)
sigma1 <- c(1, sqrt(1.5))
mu3_1 <- c( 0 , 1 , 2 )
mu3_2 <- c( 3 , 6 , 9 )
phi2_1 <- c( 0.3 , 0.9 )
phi3_2 <- c( 0.3, 0.6, 0.9)

P_list <- list(
  `p11=0.6,p22=0.4`  = matrix(c(0.6, 0.4,
                                0.6, 0.4), nrow = r, ncol = r),
  `p11=0.9,p22=0.9`  = matrix(c(0.9, 0.1,
                                0.1, 0.9), nrow = r, ncol = r),
  `p11=0.9,p22=0.98` = matrix(c(0.9, 0.1,
                                0.02, 0.98), nrow = r, ncol = r)
)

P_list_3 <- list(
  `p11=0.6,p22=0.4`  = matrix(c(0.6, 0.2, 0.2,
                                0.02 , 0.9, 0.08, 0.02,0.08,0.9), 
                              nrow = r_t3, ncol = r_t3),
  `p11=0.9,p22=0.9`  = matrix(c(0.9, 0.02,0.08,0.02,0.9,0.08,0.02,
                                0.08, 0.9), nrow = r_t3, ncol = r_t3)
)


sim <- DGP(provat,r, P_list$`p11=0.6,p22=0.4`, 1, mu_2, phi2_1,sigma_1)
sim$y
sim$states


df <- tibble(
  time  = 1:length(sim$y),
  y     = sim$y,
  state = factor(sim$states)   # make states a factor for plotting
)
df

# build segments of consecutive states
runs <- rle(as.integer(df$state))   # oppure as.numeric(), o as.character()

segments <- tibble(
  state       = factor(runs$values),   # rifacciamo il factor per il plot
  segment_len = runs$lengths
) %>%
  mutate(
    end   = cumsum(segment_len),
    start = end - segment_len + 1
  )

ggplot(df, aes(x = time, y = y)) +
  geom_rect(
    data = segments,
    inherit.aes = FALSE,
    aes(xmin = start - 0.5, xmax = end + 0.5,
        ymin = -Inf, ymax = Inf,
        fill = state),
    alpha = 0.15
  ) +
  geom_line() +
  labs(x = "Time", y = "y_t", fill = "Regime") +
  theme_minimal()



# Montecarlo simulation  --------------------------------------------------

# We create the function that makes Nit Montecarlo simulation 
# (i.e. calls the DGP function 1000 
# times estimate the number of p and q and then r each time)
montecarlo <- function(Nit, t_last ,r_last, P_last, m_last, 
                       mu_1_last, phi_1_last,sigma_last ){
  results <- rep(NA, Nit)
  for (nn in 1:Nit){
    
    sim<-DGP(t_last,r_last, P_last, m_last, mu_1_last, phi_1_last,sigma_last )
    y<-sim$y
    # get ARMA(p, q) automatically
    fit  <- auto.arima(y, d = 0, stepwise = FALSE,
                       approximation = FALSE, seasonal = F,max.p = 3, max.q=3,
                       ic="aic")
    pstar <- fit$arma[1]
    qstar <- fit$arma[2]
    
    # for model with m =1 it doesn't change whether we take ceiling or floor
    results[nn] <- ceiling( max(pstar , (qstar + 1) )/ m_last^2 ) 
  }
  # We cap at three the result shown to match the paper
  out <- c(sum(results==1), sum(results == 2), 
           sum(results == 3)) / length(results)
  out
}



# Paper replication --------------------------------------------


#global variable 
MC_iteration <- 1000
T_vec <- c(100, 200, 400)

## Table 1 -----------------------------------------------------------------


#table variables 
r = 2
m = 1
mu= c(0,1)
sigma1 <- c(1, sqrt(1.5))

#third table var
phi_list <- list(
  `phi2=0.3` = matrix(c(0.3, 0.3), nrow = m, ncol = r),
  `phi2=0.6` = matrix(c(0.3, 0.6), nrow = m, ncol = r),
  `phi2=0.9` = matrix(c(0.3, 0.9), nrow = m, ncol = r)
)
#experiment

P_list <- list(
  `p11=0.6,p22=0.4`  = matrix(c(0.6, 0.4,
                                0.6, 0.4), nrow = r, ncol = r),
  `p11=0.9,p22=0.9`  = matrix(c(0.9, 0.1,
                                0.1, 0.9), nrow = r, ncol = r),
  `p11=0.9,p22=0.98` = matrix(c(0.9, 0.1,
                                0.02, 0.98), nrow = r, ncol = r)
)



res_1_table <- lapply(phi_list, function(phi) {
  lapply(P_list, function(P) {
    setNames(
      lapply(T_vec, function(TT) {
        montecarlo(MC_iteration, TT, r, P, m, mu, phi, sigma1)
        }),
      paste0("T=", T_vec)
    )
  })
})


## Table 2 -----------------------------------------------------------------

# different table variables 
mu_2= c(0,3)


res_2_table <- lapply(phi_list, function(phi) {
  lapply(P_list, function(P) {
    setNames(
      lapply(T_vec, function(TT) {
        montecarlo(MC_iteration, TT, r, P, m, mu_2, phi, sigma1)
      }),
      paste0("T=", T_vec)
    )
  })
})
## Table 3 -----------------------------------------------------------------

#table variables 
r_t3 = 3
m = 1
sigma1 <- c(1, sqrt(1.5),1.5)

mulist<- list(
  `dist1` = matrix(c(0,1,2), nrow = m, ncol = r_t3),
  `dist3` = matrix(c(3, 6, 9), nrow = m, ncol = r_t3)
)

#third table var
phi_list <- list(
  `phi2=0.3phi3=0.3` = matrix(c(0.3, 0.3,0.3 ), nrow = m, ncol = r_t3),
  `phi2=0.6phi3=0.9` = matrix(c(0.3, 0.6, 0.9), nrow = m, ncol = r_t3)
)

P_list_3 <- list(
  `p11=0.6,p22=0.4`  = matrix(c(0.6, 0.2, 0.2,
                                0.02 , 0.9, 0.08, 0.02,0.08,0.9), 
                              nrow = r_t3, ncol = r_t3),
  `p11=0.9,p22=0.9`  = matrix(c(0.9, 0.02,0.08,0.02,0.9,0.08,0.02,
                                0.08, 0.9), nrow = r_t3, ncol = r_t3)
)

res_3_table <- lapply(mulist, function(mu) {
  lapply(phi_list, function(phi) {
  lapply(P_list_3, function(P) {
    setNames(
      lapply(T_vec, function(TT) {
        montecarlo(MC_iteration, TT, r_t3, P, m, mu, phi, sigma1)
      }),
      paste0("T=", T_vec)
    )
  })
})})

