##############################################################
# Sequential Monte Carlo Sampler
##############################################################

library(pak)
library(clipr)

library(tidyverse)
library(mnorm)

library(SpatialEpi)
library(sp)
library(sf)
library(spdep)
library(viridisLite)
library(viridis)
library(cowplot)

library(loo)
library(bayesplot)
library(cmdstanr)
library(posterior)
library(bridgesampling)
library(bridgestan)
library(smcsamplers)

#library(doParallel)
#library(doRNG)
#library(mnorm)

source("QP3_Project_fun.R")
options("cmdstanr_force_recompile" = TRUE)
setwd("~/Dropbox/QP_Alex")

# Define model and metric names
n3 <- 10
model_names  <- c("lmod1", "lmod2", "lmod3")
metric_names <- c("lsmcs", "lloo", "lbridge", "lwaic")

# Build the master list
master_list <- setNames(
	lapply(model_names, function(mod) {
		setNames(
			lapply(metric_names, function(met) vector(mode = "list", length = n3)),
			metric_names
		)
	}),
	model_names
)

# Geo data
data("scotland")
head(scotland$data)
map <- scotland$spatial.polygon
proj4string(map) <- "+proj=tmerc +lat_0=49 +lon_0=-2
+k=0.9996012717 +x_0=400000 +y_0=-100000 +datum=OSGB36
+units=km +no_defs"

# Other data
source('https://raw.githubusercontent.com/mbjoseph/CARstan/master/data/scotland_lip_cancer.RData')
W <- A

scaled_x <- c(scale(x))
X0 <- model.matrix(~ 1, data = data.frame(scaled_x = scaled_x)) #just intercept
X1 <- model.matrix(~scaled_x) #intercept and AFF

# Define MCMC parameters 
niter <- 1000   
nchains <- 4

# General models
mod_poisson_file <- 'CAR_poisson.stan'
mod_nb_file <- 'CAR_poisson_nospatial.stan'

mod_poisson <- cmdstan_model(mod_poisson_file)
mod_nb <- cmdstan_model(mod_nb_file)

####################################################
# Model 0 
####################################################
X <- X1
data0 <- list(n = nrow(X),         # number of observations
							 p = ncol(X),         # number of coefficients
							 X = X,               # design matrix
							 y = O,               # observed number of cases
							 log_offset = log(E), # log(expected) num. cases
							 W = W)               # adjacency matrix

data0_file <- "data0.json"
cmdstanr::write_stan_json(data0, file = data0_file)

# Determine optimun initial parameters
optimum_init_parameters <- opt_init_par(mod_poisson_file,data0_file)

# SMCS process
smcs0 <- qp3_fun(optimum_init_parameters)
# MCMC process
mod0 <- mod_poisson$sample(
	data = data0,
	parallel_chains = nchains,
	iter_sampling = niter,
	show_messages = FALSE,
	show_exceptions = FALSE
)


# Loo
loo_mod0 <- mod0$loo(moment_match = TRUE)
# Log Normalizing Constant
marlik_mod0 <- bridge_sampler(mod0)
# WAIC
log_lik_df <- mod0$draws("log_lik",format = "df") %>%
	as.data.frame() %>%
	select(-constant(.chain,.iteration,.draw))
dim(log_lik_df)
waic_mod0 <- waic(as.matrix(log_lik_df))

################
# Plots
################

# Fixed parameters
mod0.draws <- mod0$draws(format = "df")
mod0.draws <- mod0.draws[,c(2,3,60,61)]
smcs.draws <- apply(smcs0$particles$x,2,draws_smcs)
smcs.draws <- t(smcs.draws) 


a <- sample(mod0.draws$`beta[2]`,size = 1024,replace = FALSE)
b <- smcs.draws[,2]

c <- sample(mod0.draws$alpha,size = 1024,replace = FALSE)
d <- smcs.draws[,60]

df <- expand.grid(1:1024,c("SMCS","MCMC"),c("Beta","Alpha"))
df$Var1 <- c(b,a,d,c)
names(df) <- c("value","method","parameter")


df1 <- df %>% filter(parameter == "Beta")

mu <- ddply(df1, "method", summarise, grp.mean=mean(value))
head(mu)

p1<-ggplot(df1, aes(x=value, fill=method)) +
	geom_density(alpha=0.4)+
	geom_vline(data=mu, aes(xintercept=grp.mean, color=method),
						 linetype="dashed") +
	labs(x = expression(beta[1]), y = "Density", fill = "Method", color = "Method") +
	theme_bw()
p1

df2 <- df %>% filter(parameter == "Alpha")

mu <- ddply(df2, "method", summarise, grp.mean=mean(value))
head(mu)

p2<-ggplot(df2, aes(x=value, fill=method)) +
	geom_density(alpha=0.4)+
	geom_vline(data=mu, aes(xintercept=grp.mean, color=method),
						 linetype="dashed") +
	labs(x = expression(eta), y = "Density", fill = "Method", color = "Method") +
	theme(legend.title = element_blank()) +
	theme_bw()

legend <- get_legend(
	# create some space to the left of the legend
	p1 + theme(legend.box.margin = margin(0, 0, 0, 12))
)

p1 <- p1 + theme(legend.position="none")
p2 <- p2 + theme(legend.position="none")

p <- plot_grid(p1,p2,labels = "AUTO",nrow = 1)
p
p <- plot_grid(p,legend,labels = NULL,nrow = 1,rel_widths = c(2.5, .5))
p
ggsave2(filename = "posteriors.pdf")

# Maps
smcs.draws <- smcs.draws[,117:172]

mean <- apply(smcs_draws,2,mean)
q5 <- apply(smcs_draws,2,quantile,0.05)
q95 <- apply(smcs_draws,2,quantile,0.95)
mod0_statistics <- cbind(mean,q5,q95) %>% as.data.frame()

data_df <- scotland$data[,c("county.names", "cases")]
names(data_df) <- c("County", "Cases")

sapply(slot(map, "polygons"), function(x){slot(x, "ID")})
rownames(data_df) <- data_df$Country
# map <- SpatialPolygonsDataFrame(map, data_df, match.ID = TRUE)
scotland_sf_object <- st_as_sf(map)

# Combine
scotland_sf_object$County <- data_df$County
scotland_sf_object$Cases <- data_df$Cases
scotland_sf_object$mean <- mod0_statistics$mean
scotland_sf_object$q5 <- mod0_statistics$q5
scotland_sf_object$q95 <- mod0_statistics$q95


p1 <- ggplot(scotland_sf_object) +
	geom_sf(aes(fill = Cases)) +
	scale_fill_viridis(limits = c(0,61)) +
	theme_void()

legend <- get_legend(
	# create some space to the left of the legend
	p1 + theme(legend.box.margin = margin(0, 0, 0, 12))
)

p1 <- p1 + theme(legend.position="none")

p2 <- ggplot(scotland_sf_object) +
	geom_sf(aes(fill = mean)) +
	scale_fill_viridis(limits = c(0,61)) +
	labs(fill = "Cases") +
	theme_void() +
	theme(legend.position="none")
p3 <- ggplot(scotland_sf_object) +
	geom_sf(aes(fill = q5)) +
	scale_fill_viridis(limits = c(0,61)) +
	labs(fill = "Cases") +
	theme_void() +
	theme(legend.position="none")
p4 <- ggplot(scotland_sf_object) +
	geom_sf(aes(fill = q95)) +
	scale_fill_viridis(limits = c(0,61)) +
	labs(fill = "Cases") +
	theme_void() +
	theme(legend.position="none")

p <- plot_grid(p1,p2,p3,p4,labels = "AUTO",nrow = 2,hjust = -8,align = "hv")
p <- plot_grid(p,legend,labels = NULL,ncol = 2,rel_widths = c(3, .5))
p
ggsave2(filename = "scotland_maps.pdf")


################################
# Get simulated data
###############################

yreps <- mod0$draws(variables = "y_rep",format = "df") %>% 
	as.data.frame() %>%
	select(-c(.chain,.iteration,.draw))

for(i in 1:n3){
	print(i)

realization <- sample(1:niter*nchains,1)
O_sim <- yreps[realization,] %>%
	as.numeric()
O <- O_sim


####################################################
# Model 1 (TRUE) Poisson including x
####################################################
X <- X1
data1 <- list(n = nrow(X),         # number of observations
									p = ncol(X),         # number of coefficients
									X = X,               # design matrix
									y = O,               # observed number of cases
									log_offset = log(E), # log(expected) num. cases
									W = W)               # adjacency matrix

data_file <- "data1.json"
cmdstanr::write_stan_json(data1, file = data_file)

optimum_init_parameters <- opt_init_par(mod_poisson_file,data_file)

# SMCS process
smcs <- qp3_fun(optimum_init_parameters)
# MCMC process
mod1 <- mod_poisson$sample(
	data = data1,
	parallel_chains = nchains,
	iter_sampling = niter,
	show_messages = FALSE,
	show_exceptions = FALSE
)

# Loo
loo_mod <- mod1$loo(moment_match = TRUE)
# Log Normalizing Constant
marlik_mod <- bridge_sampler(mod1)
# WAIC
log_lik_df <- mod1$draws("log_lik",format = "df") %>% 
	as.data.frame() %>% 
	select(-c(.chain,.iteration,.draw))
dim(log_lik_df)
waic_mod <- waic(as.matrix(log_lik_df))

master_list$lmod1$lloo[[i]] <- loo_mod
master_list$lmod1$lbridge[[i]] <- marlik_mod
master_list$lmod1$lwaic[[i]] <- waic_mod 
master_list$lmod1$lsmcs[[i]] <- smcs 

####################################################
# Model 2 Poisson not including x
####################################################
X <- X0
data2 <- list(n = nrow(X),         # number of observations
							p = ncol(X),         # number of coefficients
							X = X,               # design matrix
							y = O,               # observed number of cases
							log_offset = log(E), # log(expected) num. cases
							W = W)               # adjacency matrix

data_file <- "data2.json"
cmdstanr::write_stan_json(data2, file = data_file)

optimum_init_parameters <- opt_init_par(mod_poisson_file,data_file)

# SMCS process
smcs <- qp3_fun(optimum_init_parameters)
# MCMC process
mod2 <- mod_poisson$sample(
	data = data2,
	parallel_chains = nchains,
	iter_sampling = niter,
	show_messages = FALSE,
	show_exceptions = FALSE
)

# Loo
loo_mod <- mod2$loo(moment_match = TRUE)
# Log Normalizing Constant
marlik_mod <- bridge_sampler(mod2)
# WAIC
log_lik_df <- mod2$draws("log_lik",format = "df") %>% 
	as.data.frame() %>% 
	select(-c(.chain,.iteration,.draw))
dim(log_lik_df)
waic_mod <- waic(as.matrix(log_lik_df))

master_list$lmod2$lloo[[i]] <- loo_mod
master_list$lmod2$lbridge[[i]] <- marlik_mod
master_list$lmod2$lwaic[[i]] <- waic_mod 
master_list$lmod2$lsmcs[[i]] <- smcs 

####################################################
# Model 3 Non Spatial including x
####################################################
X <- X1

data3 <- list(n = nrow(X),         # number of observations
							p = ncol(X),         # number of coefficients
							X = X,               # design matrix
							y = O,               # observed number of cases
							log_offset = log(E), # log(expected) num. cases
							W = W)               # adjacency matrix

data3_file <- "data3.json"
cmdstanr::write_stan_json(data3, file = data3_file)

optimum_init_parameters <- opt_init_par(mod_nb_file,data3_file)

# SMCS process
smcs <- qp3_fun(optimum_init_parameters)
# MCMC process
mod3 <- mod_nb$sample(
	data = data3,
	parallel_chains = nchains,
	iter_sampling = niter,
	show_messages = FALSE,
	show_exceptions = FALSE
)

# Loo
loo_mod <- mod3$loo(moment_match = TRUE)
# Log Normalizing Constant
marlik_mod <- bridge_sampler(mod3)
# WAIC
log_lik_df <- mod3$draws("log_lik",format = "df") %>% 
	as.data.frame() %>% 
	select(-c(.chain,.iteration,.draw))
dim(log_lik_df)
waic_mod <- waic(as.matrix(log_lik_df))

master_list$lmod3$lloo[[i]] <- loo_mod
master_list$lmod3$lbridge[[i]] <- marlik_mod
master_list$lmod3$lwaic[[i]] <- waic_mod 
master_list$lmod3$lsmcs[[i]] <- smcs 

}
###################################################
# Extracting data
###################################################

#smcs
smcs12 <- sapply(1:n3, FUN = function(j){
a <- sum(master_list[[1]]$lsmcs[[j]]$log_ratio_normconst)
b <- sum(master_list[[2]]$lsmcs[[j]]$log_ratio_normconst)
return(exp(a-b))
}
)

smcs13 <- sapply(1:n3, FUN = function(j){
	a <- sum(master_list[[1]]$lsmcs[[j]]$log_ratio_normconst)
	b <- sum(master_list[[3]]$lsmcs[[j]]$log_ratio_normconst)
	return(exp(a-b))
}
)
# bridge
bridge12 <- sapply(1:n3, FUN = function(j){
	a <- sum(master_list[[1]]$lbridge[[j]]$logml)
	b <- sum(master_list[[2]]$lbridge[[j]]$logml)
	return(exp(a-b))
}
)

bridge13 <- sapply(1:n3, FUN = function(j){
	a <- sum(master_list[[1]]$lbridge[[j]]$logml)
	b <- sum(master_list[[3]]$lbridge[[j]]$logml)
	return(exp(a-b))
}
)

#loo
loo12 <- sapply(1:n3, FUN = function(j){
	a <- master_list[[1]]$lloo[[j]]
	b <- master_list[[2]]$lloo[[j]]
	comp <- loo_compare(a,b)
	c1 <- sum(a$diagnostics$pareto_k>0.7)
	c2 <- sum(b$diagnostics$pareto_k>0.7)
	c3 <- as.numeric(comp[,1][2])
	c4 <- as.numeric(comp[,2][2])
	c5 <- sum(names(comp[,1])[1] == "model1")
	d <- c(c1,c2,c3,c4,c5)
	names(d) <- c("k1","k2","elpd_diff","se_diff","model1")
return(d)
}
)

loo13 <- sapply(1:n3, FUN = function(j){
	a <- master_list[[1]]$lloo[[j]]
	b <- master_list[[3]]$lloo[[j]]
	comp <- loo_compare(a,b)
	c1 <- sum(a$diagnostics$pareto_k>0.7)
	c2 <- sum(b$diagnostics$pareto_k>0.7)
	c3 <- as.numeric(comp[,1][2])
	c4 <- as.numeric(comp[,2][2])
	c5 <- sum(names(comp[,1])[1] == "model1")
	d <- c(c1,c2,c3,c4,c5)
	names(d) <- c("k1","k2","elpd_diff","se_diff","model1")
	return(d)
}
)

#waic
waic12 <- sapply(1:n3, FUN = function(j){
	a <- master_list[[1]]$lwaic[[j]]
	b <- master_list[[2]]$lwaic[[j]]
	comp <- loo_compare(a,b)
	c1 <- sum(as.numeric(a$pointwise[,2]) > 0.4)
	c2 <- sum(as.numeric(b$pointwise[,2]) > 0.4)
	c3 <- as.numeric(comp[,1][2])
	c4 <- as.numeric(comp[,2][2])
	c5 <- sum(names(comp[,1])[1] == "model1")
	d <- c(c1,c2,c3,c4,c5)
	names(d) <- c("k1","k2","elpd_diff","se_diff","model1")
	return(d)
}
)

waic13 <- sapply(1:n3, FUN = function(j){
	a <- master_list[[1]]$lwaic[[j]]
	b <- master_list[[3]]$lwaic[[j]]
	comp <- loo_compare(a,b)
	c1 <- sum(as.numeric(a$pointwise[,2]) > 0.4)
	c2 <- sum(as.numeric(b$pointwise[,2]) > 0.4)
	c3 <- as.numeric(comp[,1][2])
	c4 <- as.numeric(comp[,2][2])
	c5 <- sum(names(comp[,1])[1] == "model1")
	d <- c(c1,c2,c3,c4,c5)
	names(d) <- c("k1","k2","elpd_diff","se_diff","model1")
	return(d)
}
)

finaldf <- rbind(smcs12,smcs13,bridge12,bridge13,loo12,loo13,waic12,waic13)
write.csv(t(finaldf), file = "finaldf.csv", row.names = FALSE)
