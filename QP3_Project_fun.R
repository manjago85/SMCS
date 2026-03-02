qp3_fun <- function(initparticles){
	
	starttime <- Sys.time()
	
	# Create particles structure
	particles <- list()
	particles$n <- smctuning$nparticles          # Number of particles (N)
	particles$x <- initparticles                  # Initial particle positions (d x N matrix)
	particles$d <- dim(particles$x)[1]            # Dimension of state space
	particles$init <- pi_0(particles$x)       # Evaluate initial distribution π₀ at particles
	particles$target <- pi_target(particles$x)   # Evaluate target distribution π at particles
	
	# Helper vectors/matrices
	zerod <- rep(0, particles$d)                  # Zero vector (not used in this excerpt)
	Id <- diag(1, particles$d, particles$d)       # Identity matrix (not used in this excerpt)
	
	# Initialize inverse temperature
	lambda_current <- 0                           # Start at λ = 0 (initial distribution)
	lambdas <- c(lambda_current)                  # Store sequence of λ values
	
	# Storage for results
	log_ratio_normconst <- c()                    # Log of Z_t/Z_{t-1} at each step
	ess_realized <- c()                           # ESS achieved at each step
	xhistory <- list()                            # Store particle history
	istep <- 1                                    # Current step counter
	xhistory[[istep]] <- particles$x              # Store initial particles
	
	# Lineage tracking (for diagnostics)
	roots <- 1:particles$n                        # Track which initial particle each descended from
	roots_history <- list()                       
	roots_history[[1]] <- roots
	ahistory <- list()                            # Store ancestor indices
	ahistory[[istep]] <- 1:particles$n            # Initially, each particle is its own ancestor
	
	infos_mcmc <- list()                          # Store MCMC diagnostics (acceptance rates, etc.)
	
	# ============================================================================
	# MAIN SMCS LOOP: Continue until λ = 1 (reached target distribution)
	# ============================================================================
	
	while (lambda_current < 1) {
		
		# ==========================================================================
		# STEP 1: ADAPTIVELY DETERMINE NEXT LAMBDA using ESS criterion
		# ==========================================================================
		
		# Define function to compute ESS for a given λ increment
		ess_deltalambda <- function(lambda) {
			# Compute log importance weights for jumping from λ_current to λ
			# Weight = γ_λ(x) / γ_{λ_current}(x) = [π(x)/π₀(x)]^{λ - λ_current}
			logw <- (lambda - lambda_current) * (particles$target$logpdf - 
																					 	particles$init$logpdf)
			logw[is.na(logw)] <- -Inf  # Handle numerical issues
			
			# Compute ESS = 1 / sum(w_i^2) where w_i are normalized weights
			return(1/sum(smcsamplers::normalize_weight(logw)$nw^2))
		}
		
		# Check if we can jump all the way to λ = 1
		if (ess_deltalambda(1) > smctuning$ess_criterion * smctuning$nparticles) {
			lambda_next <- 1  # If ESS is high enough, go to target
		} else {
			# Otherwise, search for λ_next such that ESS = threshold * N
			search_results <- smcsamplers::search_lambda(lambda_current, 
																									 ess_deltalambda, 
																									 smctuning$ess_criterion * smctuning$nparticles)
			lambda_next <- search_results$x
		}
		
		# ==========================================================================
		# STEP 2: COMPUTE IMPORTANCE WEIGHTS for λ_current → λ_next
		# ==========================================================================
		
		# Log importance weights
		logweights <- (lambda_next - lambda_current) * (particles$target$logpdf - 
																											particles$init$logpdf)
		logweights[is.na(logweights)] <- -Inf
		
		# Normalize weights and get log normalizing constant increment
		nweights <- smcsamplers::normalize_weight(logweights)
		# nweights$nw contains normalized weights
		# nweights$avew contains log(mean(unnormalized weights)) = log(Z_t / Z_{t-1})
		
		# ==========================================================================
		# STEP 3: COMPUTE STATISTICS FROM WEIGHTED PARTICLES (BEFORE RESAMPLING!)
		# ==========================================================================
		# KEY POINT: Compute variances from WEIGHTED particles BEFORE resampling
		# This is what causes BIAS in the adaptive version!
		
		# Weighted mean of each dimension
		# estimated_means <- as.numeric(particles$x %*% nweights$nw)
		
		# Weighted covariance of each dimension
		# estimated_covariance <- matrix(0, particles$d, particles$d)
		# for (i in 1:particles$n) {
		# 	deviation <- particles$x[, i] - estimated_means
		# 	estimated_covariance <- estimated_covariance + 
		# 		nweights$nw[i] * (deviation %*% t(deviation))
		# }
		
		
		# For HMC: mass matrix = inverse of variance (diagonal only)
		# mass_matrix <- solve(estimated_covariance)
		# mass_chol <- chol(mass_matrix)  # Cholesky decomposition (sqrt for diagonal)
		
		estimated_means <- sapply(1:particles$d, function(component) sum(particles$x[component, 
		] * nweights$nw))
		estimated_variances <- sapply(1:particles$d, function(component) sum((particles$x[component, 
		] - estimated_means[component])^2 * nweights$nw))
		mass_matrix <- 1/estimated_variances
		mass_chol <- sqrt(mass_matrix)
		
		
		# ==========================================================================
		# STEP 4: STORE DIAGNOSTICS
		# ==========================================================================
		
		ess_realized <- c(ess_realized, 1/sum(nweights$nw^2))  # Actual ESS achieved
		log_ratio_normconst <- c(log_ratio_normconst, nweights$avew)  # log(Z_t/Z_{t-1})
		
		# ==========================================================================
		# STEP 5: RESAMPLE particles according to their weights
		# ==========================================================================
		# IMPORTANT: This happens AFTER weighting but BEFORE MCMC moves
		
		ancestors <- sample(x = 1:smctuning$nparticles, 
												size = smctuning$nparticles, 
												prob = nweights$nw, 
												replace = TRUE)
		
		# Update lineage tracking
		roots <- roots[ancestors]
		
		# Resample all particle data structures
		particles$x <- particles$x[, ancestors, drop = F]
		particles$init$logpdf <- particles$init$logpdf[ancestors]
		particles$init$gradlogpdf <- particles$init$gradlogpdf[, ancestors, drop = F]
		particles$target$logpdf <- particles$target$logpdf[ancestors]
		particles$target$gradlogpdf <- particles$target$gradlogpdf[, ancestors, drop = F]
		
		# ==========================================================================
		# STEP 6: MCMC MOVES (HMC with adapted mass matrix)
		# ==========================================================================
		# KEY: The mass matrix was computed from weighted particles BEFORE resampling
		# This creates dependence between particles and causes BIAS in Z estimate!
		
		info <- list()
		
		# Perform nmoves HMC iterations
		for (imove in 1:smctuning$nmoves) {
			
			lambda <- lambda_next  # Use the new λ value
			
			# ------------------------------------------------------------------------
			# HMC STEP 1: Sample momentum variables
			# ------------------------------------------------------------------------
			initial_momenta <- matrix(rnorm(particles$n * particles$d), 
																nrow = particles$d) * mass_chol
			
			# ------------------------------------------------------------------------
			# HMC STEP 2: Compute initial gradients
			# ------------------------------------------------------------------------
			# Gradient of log π_λ(x) = (1-λ) log π₀(x) + λ log π(x)
			grads_ <- (1 - lambda) * particles$init$gradlogpdf + 
				lambda * particles$target$gradlogpdf
			
			positions <- particles$x  # Current positions
			
			# ------------------------------------------------------------------------
			# HMC STEP 3: Leapfrog integration
			# ------------------------------------------------------------------------
			# Initial half-step for momentum
			momenta <- initial_momenta + smctuning$stepsize * grads_/2
			
			# Leapfrog steps
			for (step in 1:smctuning$nleapfrog) {
				# Full step for position
				positions <- positions + smctuning$stepsize * momenta/mass_matrix
				
				# Evaluate densities and gradients at new positions
				eval_init <- pi_0(positions)
				eval_target <- pi_target(positions)
				
				# Full step for momentum (except on last step)
				if (step != smctuning$nleapfrog) {
					momenta <- momenta + smctuning$stepsize * 
						((1 - lambda) * eval_init$gradlogpdf + 
						 	lambda * eval_target$gradlogpdf)
				}
			}
			
			# Final half-step for momentum
			momenta <- momenta + smctuning$stepsize * 
				((1 - lambda) * eval_init$gradlogpdf + 
				 	lambda * eval_target$gradlogpdf)/2
			
			# ------------------------------------------------------------------------
			# HMC STEP 4: Metropolis-Hastings acceptance
			# ------------------------------------------------------------------------
			
			# Log probability at proposed positions
			proposed_pdfs <- (1 - lambda) * eval_init$logpdf + 
				lambda * eval_target$logpdf
			
			# Log probability at current positions
			current_pdfs <- (1 - lambda) * particles$init$logpdf + 
				lambda * particles$target$logpdf
			
			# MH ratio includes both position and momentum terms
			mhratios <- proposed_pdfs - current_pdfs  # Position part
			mhratios <- mhratios + 
				(-0.5 * colSums((momenta/mass_chol)^2)) -  # Proposed momentum
				(-0.5 * colSums((initial_momenta/mass_chol)^2))  # Initial momentum
			
			# Handle numerical issues
			if (any(is.na(mhratios))) 
				mhratios[is.na(mhratios)] <- -Inf
			
			# Compute diagnostic: expected squared jumping distance
			sqjd <- mean(pmin(1, exp(mhratios)) * 
									 	colSums((particles$x - positions)^2/estimated_variances)/particles$d)
			
			# Accept or reject
			accepts <- log(runif(particles$n)) < mhratios
			
			# Update accepted particles (and all associated quantities)
			particles$x[, accepts] <- positions[, accepts, drop = F]
			particles$init$logpdf[accepts] <- eval_init$logpdf[accepts]
			particles$target$logpdf[accepts] <- eval_target$logpdf[accepts]
			particles$target$gradlogpdf[, accepts] <- eval_target$gradlogpdf[, accepts, drop = F]
			particles$init$gradlogpdf[, accepts] <- eval_init$gradlogpdf[, accepts, drop = F]
			
			# Store MCMC diagnostics
			info[[imove]] <- list(ar = mean(accepts),  # Acceptance rate
														sqjd = sqjd)          # Squared jump distance
		}
		
		# Store MCMC info for this step
		infos_mcmc[[istep]] <- info
		
		# ==========================================================================
		# STEP 7: UPDATE for next iteration
		# ==========================================================================
		
		lambda_current <- lambda_next        # Update current λ
		lambdas <- c(lambdas, lambda_current)  # Store λ sequence
		istep <- istep + 1                   # Increment step counter
		
		# Store particle history
		xhistory[[istep]] <- particles$x
		ahistory[[istep]] <- ancestors
		roots_history[[istep]] <- roots
		
	} # End while loop
	
	# ============================================================================
	# FINALIZATION
	# ============================================================================
	
	currenttime <- Sys.time()
	elapsedtime <- as.numeric(lubridate::as.duration(
		lubridate::ymd_hms(currenttime) - lubridate::ymd_hms(starttime)), "seconds")
	
	return(list(particles = particles, lambdas = lambdas, log_ratio_normconst = log_ratio_normconst, 
							ess_realized = ess_realized, elapsedtime = elapsedtime, 
							infos_mcmc = infos_mcmc, xhistory = xhistory, ahistory = ahistory, 
							roots_history = roots_history))
}

f <- function(theta) {
	pi_t$log_density(theta, propto = FALSE, jacobian = TRUE) * (-1)
}

grad_f <- function(theta) {
	pi_t$log_density_gradient(theta, propto = FALSE, jacobian = TRUE)$gradient * (-1)
}

pi_0 <- function(x) {
	result <- dmnorm(
		t(x),
		mean = mu_0,
		sigma = c * Sigma_0,
		log = TRUE,
		grad_x = TRUE
	)
	
	return(list(logpdf = as.numeric(result[[1]]), 
							gradlogpdf = t(result[[2]])))
}

pi_target_vector <- function(x) {
	pi_t$log_density_gradient(x, propto = TRUE, jacobian = TRUE)	
}

pi_target <- function(x){
	n <- ncol(x)
	d <- nrow(x)
	
	logpdf <- numeric(n)
	gradlogpdf <- matrix(0, nrow = d, ncol = n)
	
	for(i in 1:n) {
		result <- pi_target_vector(x[, i])
		logpdf[i] <- result[[1]]
		gradlogpdf[, i] <- result[[2]]
	}
	
	# Return as list
	return(list(logpdf = logpdf, gradlogpdf = gradlogpdf))
}


opt_init_par <- function(stan_mod_string,data_string) {

pi_t <<- StanModel$new(
	stan_mod_string,
	data_string,
	548
)

theta_n <- pi_t$param_unc_num()
theta0 <- rep(0,theta_n)

opt <- optim(
	par = theta0,
	fn = f,
	gr = grad_f,
	method = "L-BFGS-B",
	control = list(maxit = 2000),
	hessian = TRUE
)

mu_0 <- opt$par
H <- opt$hessian
Sigma_0 <- solve(H)
c <- 2.38^2/theta_n

return(list(mu_0 = mu_0, Sigma_0 = Sigma_0, theta_n = theta_n, c = c))
}

draws_smcs <- function(x){
	pi_t$param_constrain(theta = x,
											 include_tp = FALSE,
											 include_gq = TRUE,
											 rng = rng)
}
