// Combine-to-game translation model. Data: R/translation_model.R.
//
// Level 1, every frame, same form in both settings (Nguyen & Yurko 2026):
//   step:  y_step ~ Normal(mu_step, sigma),        y_step = asin(sqrt(step_len / 1.25))
//          mu_step   = a_step[up] + rho_step[sp] lag_step + Xs b_step[sp] + u_j[phase]
//                      (+ Xg b_game_step[phase], game frames)
//          log sigma = zeta[up] + s_j[phase]
//   turn:  y_turn ~ VonMises(mu_turn, kappa),      + = toward the break side
//          tan(mu_turn / 2) = a_turn[up] + rho_turn[sp] lag_turn + Xs b_turn[sp] (+ Xg b_game_turn[phase], game)
//          1 / kappa        = exp(-(g_kappa[up] + w_j[phase])) + v_noise      (w_j: break, exit)
//   v_noise: turn-angle variance from position jitter (sigma_pos per axis, measured on
//   stationary frames; R/translation_model.R), sigma_pos^2 (1/l_t^2 + (1/l_t + 1/l_t-1)^2 +
//   1/l_t-1^2) for step lengths l (yd per frame). kappa's player part is the body's
//   consistency net of tracking noise only: no adjustment for a player's speed.
//   break frames of the cells with real cuts (cut_cell: combine curl, comeback; game hitch,
//   in, out), a population-level cut-frame mixture:
//          y_turn ~ (1 - pi) VonMises(mu_turn, kappa) + pi VonMises(mu_turn + d_cut[up], exp(lk_cut[up]))
//          logit pi = e_cut[up] + eta_cut[setting] turn_remaining
//   d_cut > 0: a cut frame turns further toward the break side, with its own spread. No
//   player term (a player-level cut rate, break turn sharpness, was tested and dropped as
//   not measurable); kappa, and so turn control, is the consistency outside cut frames.
//   up = setting x unit x phase, sp = setting x phase; predictors are centered within up.
// Abilities: 8 components, numbered k = 1..9 as in the slides (k = 4, break turn
// sharpness, is not in the model; thetaC / thetaG keep 9 columns so k means the same
// everywhere, and column 4 is 0): 1-3 u speed (stem, break, exit), 5-6 w turn control
// (break, exit), 7-9 s step variability (stem, break, exit). 3-cone frames see the combine
// abilities through loadings lam3c.
// Level 2: theta_C ~ N(0, tau_C); theta_G ~ N(lambda theta_C, tau_G); components
//   independent; soft sum-to-zero on abilities 5-9 per side. Combine abilities are
//   non-centered; game abilities non-centered for the speed components (tau_G ~ 0.001
//   funnel) and centered for the rest. rho = lambda on the correlation scale.
// Formulation: README.md and the slides (Step-and-Turn Framework, Prior Distributions).

functions {
  real frames_partial(array[] int idx, int start, int end,
                      vector y_step, vector y_turn, vector lag_step, vector lag_turn, vector log_vnoise,
                      matrix Xs, matrix Xg, array[] int rowid, array[] int setg,
                      vector is_stem, vector is_brk, vector is_exit, vector is_game,
                      array[] int ph, array[] int up, array[] int sp,
                      vector a_step, vector a_turn, vector g_kappa, vector zeta,
                      vector rho_step, vector rho_turn, matrix b_step, matrix b_turn,
                      matrix b_game_step, matrix b_game_turn,
                      vector tr, array[] int cut_cell, vector e_cut, vector d_cut, vector lk_cut, vector eta_cut,
                      matrix theta_all) {
    int M = end - start + 1;
    array[M] int n = idx;
    matrix[M, 9] th = theta_all[rowid[n]];     // 3-cone frames point at the loaded block
    vector[M] s1 = is_stem[n];
    vector[M] s2 = is_brk[n];
    vector[M] s3 = is_exit[n];
    vector[M] gg = is_game[n];
    vector[M] mu_s = a_step[up[n]] + rho_step[sp[n]] .* lag_step[n]
                     + rows_dot_product(Xs[n], b_step[sp[n]])
                     + s1 .* th[, 1] + s2 .* th[, 2] + s3 .* th[, 3]
                     + gg .* rows_dot_product(Xg[n], b_game_step[ph[n]]);
    vector[M] sig = exp(zeta[up[n]] + s1 .* th[, 7] + s2 .* th[, 8] + s3 .* th[, 9]);
    vector[M] eta = a_turn[up[n]] + rho_turn[sp[n]] .* lag_turn[n]
                    + rows_dot_product(Xs[n], b_turn[sp[n]])
                    + gg .* rows_dot_product(Xg[n], b_game_turn[ph[n]]);
    vector[M] lb = g_kappa[up[n]] + s2 .* th[, 5] + s3 .* th[, 6];          // log body concentration
    vector[M] lk;                                                            // log total concentration
    for (i in 1:M) lk[i] = -log_sum_exp(-lb[i], log_vnoise[n[i]]);
    vector[M] mu_t = 2 * atan(eta);
    real lp = normal_lpdf(y_step[n] | mu_s, sig);
    for (i in 1:M) {
      int t = n[i];
      real lv = von_mises_lpdf(y_turn[t] | mu_t[i], exp(lk[i]));
      if (is_brk[t] == 1 && cut_cell[up[t]] == 1) {
        real lpi = e_cut[up[t]] + eta_cut[setg[t]] * tr[t];
        lp += log_sum_exp(log1m_inv_logit(lpi) + lv,
                          log_inv_logit(lpi) + von_mises_lpdf(y_turn[t] | mu_t[i] + d_cut[up[t]], exp(lk_cut[up[t]])));
      } else {
        lp += lv;
      }
    }
    return lp;
  }
}

data {
  int<lower=1> N;                         // frames
  int<lower=1> J;                         // players
  int<lower=1> U;                         // setting x unit x phase groups
  int<lower=1> Ps;                        // shared covariates
  int<lower=1> Pg;                        // game covariates
  array[N] int<lower=1, upper=J> jj;
  array[N] int<lower=1, upper=2> setg;    // 1 combine, 2 game
  array[N] int<lower=0, upper=1> tc;      // 3-cone frame
  array[N] int<lower=1, upper=3> ph;
  array[N] int<lower=1, upper=U> up;
  array[N] int<lower=1, upper=6> sp;
  vector[N] y_step;
  vector[N] y_turn;
  vector[N] lag_step;
  vector[N] lag_turn;
  vector[N] log_vnoise;                   // log turn-angle variance from position jitter
  matrix[N, Ps] Xs;
  matrix[N, Pg] Xg;
  int<lower=0, upper=J> JC;
  array[JC] int<lower=1, upper=J> idxC_obs;
  int<lower=0, upper=J> JG;
  array[JG] int<lower=1, upper=J> idxG_obs;
  array[J - JG] int<lower=1, upper=J> idxG_mis;
  int<lower=1, upper=Ps> tr_col;          // turn remaining among the shared covariates
  array[U] int<lower=0, upper=1> cut_cell; // cells with the cut-frame mixture (break cells only)
  int<lower=1> grainsize;
}

transformed data {
  int K = 9;
  int KA = 8;
  array[KA] int comp = {1, 2, 3, 5, 6, 7, 8, 9};          // estimated components
  int K3 = max(tc) == 1 ? KA : 0;                         // 3-cone loadings
  array[N] int idx = linspaced_int_array(N, 1, N);        // frames, sliced by reduce_sum
  array[N] int rowid;                     // 1..J combine, J+1..2J game, 2J+1..3J 3-cone
  vector[N] is_stem; vector[N] is_brk; vector[N] is_exit; vector[N] is_game;
  vector[N] tr = Xs[, tr_col];
  {
    for (n in 1:N) {
      rowid[n] = tc[n] == 1 ? jj[n] + 2 * J : jj[n] + (setg[n] - 1) * J;
      is_stem[n] = ph[n] == 1; is_brk[n] = ph[n] == 2; is_exit[n] = ph[n] == 3;
      is_game[n] = setg[n] == 2;
    }
  }
}

parameters {
  vector[U] a_step;
  vector[U] a_turn;
  vector[U] g_kappa;
  vector[U] zeta;
  vector[6] rho_step;
  vector[6] rho_turn;
  matrix[6, Ps] b_step;
  matrix[6, Ps] b_turn;
  matrix[3, Pg] b_game_step;
  matrix[3, Pg] b_game_turn;
  vector[U] e_cut;                        // cut-frame log-odds intercept (used on cut cells)
  vector<lower=0>[U] d_cut;               // cut-frame extra turn (rad)
  vector[U] lk_cut;                       // cut-frame log concentration
  vector[2] eta_cut;                      // turn remaining -> cut-frame log-odds, by setting
  vector<lower=0>[KA] tau_C;
  matrix[KA, J] zC;
  vector<lower=0>[KA] tau_G;
  matrix[JG, KA] thetaG_raw;              // speed (comp 1-3): standardized; others: the ability
  matrix[KA, J - JG] zG_mis;
  vector[KA] lambda;
  vector[K3] lam3c;
}

transformed parameters {
  matrix[J, K] thetaC = rep_matrix(0, J, K);
  matrix[J, K] thetaG = rep_matrix(0, J, K);
  {
    matrix[J, KA] tCa = (diag_pre_multiply(tau_C, zC))';   // estimated components, in comp order
    matrix[J, KA] muG = tCa * diag_matrix(lambda);
    matrix[J, KA] tGa;
    matrix[JG, KA] tg;
    for (a in 1:KA) {
      if (a <= 3) tg[, a] = muG[idxG_obs, a] + tau_G[a] * thetaG_raw[, a];
      else tg[, a] = thetaG_raw[, a];
    }
    tGa[idxG_obs] = tg;
    if (J > JG) tGa[idxG_mis] = muG[idxG_mis] + (diag_pre_multiply(tau_G, zG_mis))';
    thetaC[:, comp] = tCa;
    thetaG[:, comp] = tGa;
  }
}

model {
  a_step ~ normal(0.6, 0.3);
  a_turn ~ normal(0, 0.05);
  g_kappa ~ normal(5, 0.8);
  zeta ~ normal(-3, 0.75);
  rho_step ~ normal(0.8, 0.2);
  rho_turn ~ normal(0.5, 0.3);
  to_vector(b_step) ~ normal(0, 0.05);
  to_vector(b_turn) ~ normal(0, 0.05);
  to_vector(b_game_step) ~ normal(0, 0.05);
  to_vector(b_game_turn) ~ normal(0, 0.05);
  e_cut ~ normal(-3, 1.5);
  d_cut ~ normal(0, 0.5);
  lk_cut ~ normal(1, 1.5);
  eta_cut ~ normal(0, 1);
  tau_C ~ student_t(3, 0, 0.25);
  tau_G ~ student_t(3, 0, 0.25);
  to_vector(zC) ~ std_normal();
  {
    matrix[JG, KA] muG_obs = (thetaC[:, comp] * diag_matrix(lambda))[idxG_obs];
    for (a in 1:KA) {
      if (a <= 3) thetaG_raw[, a] ~ std_normal();
      else thetaG_raw[, a] ~ normal(muG_obs[, a], tau_G[a]);
    }
  }
  to_vector(zG_mis) ~ std_normal();
  lambda ~ normal(0, 0.5);
  lam3c ~ normal(1, 0.5);
  for (a in 4:KA) {                       // soft sum-to-zero, abilities 5-9
    sum(thetaG[idxG_obs, comp[a]]) ~ normal(0, 0.001 * JG);
    sum(thetaC[idxC_obs, comp[a]]) ~ normal(0, 0.001 * JC);
  }
  {
    matrix[J, K] th3 = thetaC;            // abilities as seen on 3-cone frames
    if (K3 > 0) th3[:, comp] = thetaC[:, comp] * diag_matrix(lam3c);
    target += reduce_sum(frames_partial, idx, grainsize,
                         y_step, y_turn, lag_step, lag_turn, log_vnoise, Xs, Xg, rowid, setg,
                         is_stem, is_brk, is_exit, is_game, ph, up, sp,
                         a_step, a_turn, g_kappa, zeta, rho_step, rho_turn, b_step, b_turn,
                         b_game_step, b_game_turn, tr, cut_cell, e_cut, d_cut, lk_cut, eta_cut,
                         append_row(append_row(thetaC, thetaG), th3));
  }
}

generated quantities {
  vector[K] rho = rep_vector(not_a_number(), K);   // NaN: k = 4
  for (a in 1:KA) {
    real vC = square(tau_C[a]);
    real vG = square(tau_G[a]);
    rho[comp[a]] = lambda[a] * sqrt(vC / (square(lambda[a]) * vC + vG));
  }
}
