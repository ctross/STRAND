def numpyro_bsrm_model(
    np, jax, numpyro, dist, jnp, 
    outcome_mode,
    export_network,
    long_outcome_set_np,
    long_exposure_set_np,
    long_mask_set_np,
    long_ids_int,
    long_cu_ids_int,
    block_mu_np,
    block_sigma_np,
    prior_12_1, prior_12_2,
    prior_13_1, prior_13_2,
    prior_14_1, prior_14_2,
    prior_15_1, prior_15_2,
    prior_16_1, prior_16_2,
    prior_17_1,
    prior_18_1,
    S, penalty, stop_reflection_invariance,
    prior_23_1, prior_23_2,
    long_focal_set_np,
    long_target_set_np,
    long_dyad_set_np,
    long_block_set_np,
    long_focal_set_cu_np,
    long_target_set_cu_np,
    long_within_set_cu_np,
    long_between_set_cu_np,
    N_dyads,
    N_dyads_cu,
    N_id,
    N_cu,
    N_var_focal,
    N_var_target,
    N_var_dyad,
    N_var_block,
    N_var_cu_focal,
    N_var_cu_target,
    N_var_cu_within,
    N_var_cu_between,
    N_layers,
    A_F, A_T, A_D,
    A_F_cu, A_T_cu, 
    A_W_cu, A_B_cu,
    prior_loadings):

    # Observation noise (for Gaussian outcome)
    error_sigma = numpyro.sample("error_sigma", dist.TruncatedNormal(loc=prior_23_1, scale=prior_23_2, low=0.0))

    # Block, focal, target, dyad effects
    block_effects = numpyro.sample("block_effects", dist.Normal(block_mu_np, block_sigma_np))
    focal_effects = numpyro.sample("focal_effects", dist.Normal(jnp.full((N_var_focal,), prior_12_1), jnp.full((N_var_focal,), prior_12_2)))
    target_effects = numpyro.sample("target_effects", dist.Normal(jnp.full((N_var_target,), prior_13_1), jnp.full((N_var_target,), prior_13_2)))
    dyad_effects = numpyro.sample("dyad_effects", dist.Normal(jnp.full((N_var_dyad,), prior_14_1), jnp.full((N_var_dyad,), prior_14_2)))

    # CU focal, target, within, between effects
    cu_focal_effects = numpyro.sample("cu_focal_effects", dist.Normal(jnp.full((N_var_cu_focal,), prior_12_1), jnp.full((N_var_cu_focal,), prior_12_2)))
    cu_target_effects = numpyro.sample("cu_target_effects", dist.Normal(jnp.full((N_var_cu_target,), prior_13_1), jnp.full((N_var_cu_target,), prior_13_2)))
    cu_within_effects = numpyro.sample("cu_within_effects", dist.Normal(jnp.full((N_var_cu_within,), prior_14_1), jnp.full((N_var_cu_within,), prior_14_2)))
    cu_between_effects = numpyro.sample("cu_between_effects", dist.Normal(jnp.full((N_var_cu_between,), prior_14_1), jnp.full((N_var_cu_between,), prior_14_2)))

    # Linear predictor for each observation
    mu = (
        jnp.tensordot(long_block_set_np, block_effects, axes=1) +
        jnp.tensordot(long_focal_set_np, focal_effects * A_F, axes=1) +
        jnp.tensordot(long_target_set_np, target_effects * A_T, axes=1) +
        jnp.tensordot(long_dyad_set_np, dyad_effects * A_D, axes=1) 
    )
    # dim N_dyads x 2

    # Linear predictor for each observation
    cu_mu = (
        jnp.tensordot(long_focal_set_cu_np, cu_focal_effects * A_F_cu, axes=1) +
        jnp.tensordot(long_target_set_cu_np, cu_target_effects * A_T_cu, axes=1) +
        jnp.tensordot(long_within_set_cu_np, cu_within_effects * A_W_cu, axes=1) +
        jnp.tensordot(long_between_set_cu_np, cu_between_effects * A_B_cu, axes=1)
    )
    # dim N_dyads x 2

    # Dyad random effects
    dr_L = numpyro.sample("dr_L", dist.LKJCholesky(2, prior_18_1))
    dr_sigma = numpyro.sample("dr_sigma", dist.TruncatedNormal(loc=prior_16_1, scale=prior_16_2, low=0.0))
    dr_sigma_temp = jnp.expand_dims(jnp.repeat(dr_sigma, 2), 1)
    dr_sigma_scaled = dr_sigma_temp * dr_L

    if export_network == 1:
        dr_raw = numpyro.sample("dr_raw", dist.Normal(jnp.zeros((2, N_dyads)), 1))
    else:
        dr_raw = numpyro.sample("dr_raw", dist.Normal(jnp.zeros((2, N_dyads)), 1), infer={"num_samples": 0})

    dr = jnp.transpose(jnp.matmul(dr_sigma_scaled, dr_raw))
    # dim N_dyads x 2

    # Sender–receiver effects
    sr_L = numpyro.sample("sr_L", dist.LKJCholesky(2, prior_17_1))
    sr_sigma = numpyro.sample("sr_sigma", dist.TruncatedNormal(loc=jnp.full((2,), prior_15_1), scale=jnp.full((2,), prior_15_2), low=jnp.full((2,), 0.0)))
    sr_sigma_temp = jnp.expand_dims(sr_sigma, 1)
    sr_sigma_scaled = sr_sigma_temp * sr_L
    sr_raw = numpyro.sample("sr_raw", dist.Normal(jnp.zeros((2, N_id)), 1))
    gr = jnp.transpose(jnp.matmul(sr_sigma_scaled, sr_raw))
    # dim N x 2

    # Expand sender/receiver effects into observation-level data
    i_idx = long_ids_int[:, 0]
    j_idx = long_ids_int[:, 1]
    S_i = gr[i_idx, 0]
    S_j = gr[j_idx, 0]
    R_i = gr[i_idx, 1]
    R_j = gr[j_idx, 1]
    gr_long = jnp.stack([S_i + R_j, S_j + R_i], axis=1)
    # dim N_dyads x 2

    # CU sender-receiver-within effects, columns = (sender, receiver, within)
    cu_sr_L = numpyro.sample("cu_sr_L", dist.LKJCholesky(3, prior_17_1))
    cu_sr_sigma = numpyro.sample("cu_sr_sigma", dist.TruncatedNormal(loc=jnp.full((3,), prior_15_1), scale=jnp.full((3,), prior_15_2), low=jnp.full((3,), 0.0)))
    cu_sr_sigma_temp = jnp.expand_dims(cu_sr_sigma, 1)
    cu_sr_sigma_scaled = cu_sr_sigma_temp * cu_sr_L
    cu_sr_raw = numpyro.sample("cu_sr_raw", dist.Normal(jnp.zeros((3, N_cu)), 1))
    cu_gr = jnp.transpose(jnp.matmul(cu_sr_sigma_scaled, cu_sr_raw))
    # dim N_cu x 3

    # Map from gr (N x 2) to gr_long (N_dyads x 2)
    i_cu_idx = long_cu_ids_int[:, 0]
    j_cu_idx = long_cu_ids_int[:, 1]
    S_cu_i = cu_gr[i_cu_idx, 0]
    S_cu_j = cu_gr[j_cu_idx, 0]
    R_cu_i = cu_gr[i_cu_idx, 1]
    R_cu_j = cu_gr[j_cu_idx, 1]
    gr_cu_long = jnp.stack([S_cu_i + R_cu_j, S_cu_j + R_cu_i], axis=1)

    # CU dyadic effects, one raw pair per unordered pair of CUs
    cu_within_mu = numpyro.sample("cu_within_mu", dist.Normal(prior_14_1, prior_14_2))
    cu_dr_L = numpyro.sample("cu_dr_L", dist.LKJCholesky(2, prior_18_1))
    cu_dr_sigma = numpyro.sample("cu_dr_sigma", dist.TruncatedNormal(loc=prior_16_1, scale=prior_16_2, low=0.0))
    cu_dr_sigma_temp = jnp.expand_dims(jnp.repeat(cu_dr_sigma, 2), 1)
    cu_dr_sigma_scaled = cu_dr_sigma_temp * cu_dr_L
    cu_dr_raw = numpyro.sample("cu_dr_raw", dist.Normal(jnp.zeros((2, N_dyads_cu)), 1))
    cu_dr_temp = jnp.transpose(jnp.matmul(cu_dr_sigma_scaled, cu_dr_raw))
    # dim N_dyads_cu x 2

    # Map cu_dr_temp (N_dyads_cu x 2) onto the N_cu x N_cu matrix cu_dr
    cu_a, cu_b = np.triu_indices(N_cu, k=1)
    cu_dr = jnp.zeros((N_cu, N_cu))
    cu_dr = cu_dr.at[cu_a, cu_b].set(cu_dr_temp[:, 0])
    cu_dr = cu_dr.at[cu_b, cu_a].set(cu_dr_temp[:, 1])
 
    # Fill the diagonal with the within-CU effects
    cu_diag = np.arange(N_cu)
    cu_dr = cu_dr.at[cu_diag, cu_diag].set(cu_within_mu + cu_gr[:, 2])
 
    # Map cu_dr (N_cu x N_cu) to dr_cu_long (N_dyads x 2)
    cu_dr_flat = cu_dr.ravel()
    dr_cu_long = jnp.stack([
        cu_dr_flat[i_cu_idx * N_cu + j_cu_idx],  
        cu_dr_flat[j_cu_idx * N_cu + i_cu_idx],   
    ], axis=1)

    # Outcome models
    linear_model = mu + dr + gr_long + cu_mu + gr_cu_long + dr_cu_long
    p = jax.nn.sigmoid(linear_model)
    keep_mask = jnp.asarray(long_mask_set_np).astype(bool)

    if export_network == 1:
        numpyro.deterministic("p", p)

    # Outcome regression
    alpha = numpyro.sample("alpha", dist.Normal(jnp.zeros((N_layers, 1, 1)), 2.0))
    pl = jnp.asarray(prior_loadings, dtype=float).reshape(N_layers, 1, 1)
    beta_0 = numpyro.sample("beta_0", dist.TruncatedNormal(loc=4.0, scale=2.0, low=0.0))
    beta_raw = numpyro.sample("beta_raw", dist.TruncatedNormal(loc=jnp.full((N_layers - 1, 1, 1), 4.0), scale=2.0, low=0.0))
    beta_unscaled = jnp.concatenate([jnp.reshape(beta_0, (1, 1, 1)), beta_raw], axis=0)
    beta = numpyro.deterministic("beta", beta_unscaled * pl)

    with numpyro.handlers.mask(mask=keep_mask):
        if outcome_mode == 1:
            numpyro.sample("obs", dist.Bernoulli(logits=alpha + beta * p), obs=long_outcome_set_np)
        elif outcome_mode == 2:
            numpyro.sample("obs", dist.Binomial(total_count=long_exposure_set_np, logits=alpha + beta * p), obs=long_outcome_set_np)
        elif outcome_mode == 3:
            numpyro.sample("obs", dist.Poisson(rate=jnp.exp(alpha + beta * p)), obs=long_outcome_set_np)
        elif outcome_mode == 4:
            numpyro.sample("obs", dist.Normal(loc=alpha + beta * p, scale=error_sigma), obs=long_outcome_set_np)

    # Penalty term to prevent label switching
    if stop_reflection_invariance == 1:
        numpyro.factor("reflection_penalty", -0.5 * (jnp.sum(p) - S)**2 / penalty**2)

    # Store correlation matrices for diagnostics
    numpyro.deterministic("G_corr", jnp.matmul(sr_L, sr_L.T))
    numpyro.deterministic("D_corr", jnp.matmul(dr_L, dr_L.T))
    numpyro.deterministic("G_cu_corr", jnp.matmul(cu_sr_L, cu_sr_L.T))
    numpyro.deterministic("D_cu_corr", jnp.matmul(cu_dr_L, cu_dr_L.T))
