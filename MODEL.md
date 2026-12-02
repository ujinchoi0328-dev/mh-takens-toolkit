# Input contract and derivations

## Request

Use the example JSONs as templates. Omit a branch when its inputs are unavailable;
a valid abstention is part of the interface. Values for all exact calculations are
JSON integers or rational strings. Use decimal strings for finite-precision
recordings and report an appropriate error bound separately.

| Key | Meaning |
|---|---|
| `repeats` | `[group][repeat][coordinate]`; each group measures the same latent vector. Same positive repeat count and coordinate dimension in every group. |
| `dimension_points` | Optional complete vectors, overriding the repeat means *only* for the diagnostic. No imputation. Use a representation that is relevant to the subsequent design. |
| `radii`, `min_neighbors` | Increasing positive diagnostic radii (at least 2); minimum inner count, default 12. The diagnostic takes up to 64 evenly spaced anchors in input order. |
| `circle_support` | Optional fixed-unit-circle verifier settings, only for planar repeats. |
| `linear_model` | Optional exact nominal `step_matrix` (square and invertible, up to 16 state coordinates) and `sensor_matrix` (one row per labeled sensor); may be different from the geometry representation. |
| `design_bank` | List of named candidate mask families, each with `masks`: a list of possible schedules (schedule = one list of observed zero-based sensor indices per epoch). Every prospective schedule ends in a reading. The guarantee is only over the supplied schedules. |
| `window` | Time-ordered list of objects with parallel `indices` and `values` lists. Missing readings are omitted. An entirely missing epoch is an empty pair of lists. Sample times are consecutive integer epochs of the same model step. |

## Geometry and intrinsic dimension

`circle_support` requires `fill_radius` and `fill_failure_bound`: external bounds on
the fill distance from the true latent support to the sampled latent points and the
probability that this bound fails. The latent draws must lie on the true support.
For example, in the deterministic unit-circle fixture, the latent sample itself is
a rational circle net of known mesh. Real data need a justified fill bound; neither
sample scatter nor fitted circle radius supplies one automatically.

Either provide `mean_noise_bound` directly (a deterministic bound on **all** recorded
mean errors), or use `noise_model: "iid_isotropic_gaussian"` with at least two
replicates, per-reading `recording_l2_bound`, and positive integer
`variance_tail_exponent` and `max_noise_tail_exponent`. The Gaussian model requires
independent centered isotropic Gaussian errors with a common variance, independent
of the latent vectors, and a valid bound on every recording perturbation.
Set `circle_net_steps` (default 16; larger is usually tighter but slower) and
`max_hausdorff_radius` in the same Euclidean units.

With n groups and k replicates in R², the exact unrecorded sum of squared within-group
residuals divided by the unknown variance is chi-square with ν=2n(k−1) degrees of
freedom, by orthogonal projection away from the within-group means. Let S_rec be
the squared residual norm of recorded values and ρ the per-reading L2 error
bound. The projection is a contraction, so the unrecorded residual norm is at
most sqrt(S_rec)+ρ sqrt(nk). Laurent–Massart gives variance upper bound

    U = [sqrt(S_rec) + ρ sqrt(nk)]² / [ν − 2 sqrt(ν m)]

with failure probability at most exp(−m) ≤ 2⁻ᵐ, provided the denominator is
positive. The code rounds squared-root operations outward in the safe direction.
For a Gaussian mean error E in R²,
P(||E||² > 4b σ²/k) = exp(−2b) ≤ 2·2⁻ᵇ.
Apply this tail inequality to the unknown true variance first, then substitute
its upper bound on the calibration event. The displayed failure budget charges
both events (and the external fill event), without assuming they are independent.
The bound on the recorded mean error is sqrt(4bU/k)+ρ. This is not a check that
the Gaussian model is true.

The witness net uses the rational chart z(t)=((1−t²)/(1+t²),2t/(1+t²)) for t in
[0,1] and its quarter-turns. Since ||z′(t)||=2/(1+t²)≤2, a parameter grid with
step 1/k_net covers the circle within 1/k_net. For the finite set of recorded
means Y, the largest nearest-net distance upper-bounds the Y-to-circle distance.
The largest net-to-Y distance plus 1/k_net upper-bounds the opposite direction.
Writing e for the maximum of these two bounds, a for the maximum mean error, and
h for the asserted latent fill radius, the triangle inequality yields
d_H(latent support, circle)≤h+a+e. This does not say that the true support is
a circle, has positive reach, or has dimension 1.

For the dimension diagnostic at anchor i, count N_i(r) among the other vectors.
At adjacent radii r<s use [log N_i(s)−log N_i(r)]/[log s−log r] when both counts
grow and the inner count is adequate. The code requires at least five eligible
anchors at each scale and agreement across the rounded scale medians. The
suggested count 2d+1 is a planning heuristic; the generic Takens conditions are
not tested by computing a dimension proposal.

## Terminal state and forecasts

Let A be the nominal linear step matrix and H the sensor matrix. For the last
observed epoch m, the row at epoch t and sensor j is H_j A^(t−m). Thus B maps
the nominal terminal state z to the readings in their recorded order. Let
`observation_noise_l2` bound the norm of the stacked measurement error, and
`terminal_map_error_l2` bound the discrepancy between the nominal and true
stacked terminal maps at the true state, including any model mismatch within
the observation window. These are independent evidence requirements; the
subsequent forecast model-error bound does not automatically justify the window
map bound.

The code checks BᵀB−c²I ≻ 0 with exact Schur pivots for a positive rational c,
so c is a valid lower Euclidean separation bound in the full ambient state
space. If B lacks full column rank, we abstain; an immersion or injection on a
nonlinear subset might still exist but is not verified by this implementation.
The least-squares solution is an unconstrained full-space estimate, not asserted
to lie on a latent manifold. If y are the readings, r≥||B z_hat−y||₂, and η,β
are the two bounds above, the triangle inequality gives

    c ||z_hat−z||₂ ≤ ||B z_hat−y||₂ + ||y−Bz||₂ ≤ r+η+β.

For forecasting, supply `step_error_linf` ≥ ||Az−F(z)||∞ on the relevant true
trajectory, `tolerance_linf`, and `horizon` (0–128). With nominal update
z_hat'=A z_hat, using the induced infinity matrix norm L=max_i Σ_j|A_ij|:

    ||z_hat'−F(z)||∞ ≤ L ||z_hat−z||∞ + ||Az−F(z)||∞.

The Euclidean initialization bound also bounds infinity error. Recursing with
these supplied constants proves each released ball in the infinity norm.
A conditional envelope is not a claimed percentage coverage; if external
error events are probabilistic, a separate justified joint failure budget is
needed. Forecast output includes the absolute zero-indexed epoch and lead
relative to the last observed epoch.
