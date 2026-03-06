data {
  int<lower=1> n;
  int<lower=1> p;
  matrix[n, p] X;
  array[n] int<lower=0> y;
  vector[n] log_offset;
}

parameters {
  vector[p] beta;
}

model {
  beta ~ normal(0, 1);
  y ~ poisson_log(X * beta + log_offset);
}

generated quantities {
  vector[n] eta = X * beta + log_offset;
  vector[n] lambda = exp(eta);

  array[n] int y_rep;
  vector[n] log_lik;

  for (i in 1:n) {
    y_rep[i] = poisson_rng(lambda[i]);
    log_lik[i] = poisson_lpmf(y[i] | lambda[i]);
  }
}
