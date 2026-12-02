# MH → Takens: from observations to conditional forecasts

A dependency-free Python reference implementation joining two different questions:
what the data say about their **observation-space geometry**, and what a known
sensor/dynamics model guarantees about **state reconstruction with missing readings**.
It returns separate outcomes for those questions, including explicit abstentions.

한국어: 반복 관측으로 관측공간의 구조를 점검하고, 내재차원 추정치를 관측 설계의
참고로 씁니다. 결측좌표는 보간하지 않습니다. 관측 패턴별 분리 하한과 오차 예산이
확보된 경우에만 상태 및 유한시간 예측 오차구간을 냅니다. 아래 세 가지 예제와 테스트는
외부 라이브러리 없이 실행됩니다.

## Quick start

Python 3.10+; run from the extracted repository root:

    python bridge.py examples/dimension_to_forecast.json --output output.json
    python bridge.py examples/same_count_abstain.json
    python bridge.py examples/quarter_repeat_pass.json
    python -m unittest discover -s tests -v

The provided examples are deterministic synthetic controls. The first uses a planar
rotation with rational entries and reads one sensor at each of two epochs. It
proposes dimension 1, verifies a positive mask separation bound, reconstructs the
right-endpoint state exactly in the fixture, and releases leads 1–3 of an 8-lead
request. Lead 4 exceeds the stipulated tolerance. In both quarter-period examples,
there are two readings and the MH output is identical. Repeating the sensor
recovers the state; switching the sensor makes the two rows collinear, so the
algorithm abstains. An empty trailing epoch is a forecast target, not a recovered
state. The tests also exercise initial uncertainty, model error, and missing inputs.

## One request, four separate decisions

1. **Geometry.** For a fixed planar *unit-circle witness*, form rational means of
   repeated measurements. If a bound on latent support coverage and the measurement
   errors is supplied or available under the Gaussian contract below, verify a
   two-sided distance bound and compare with the requested tolerance.
2. **Dimension.** Compute a local mass-growth slope across adjacent radii and
   aggregate medians. If the rounded medians disagree or neighbors are too sparse,
   withhold the proposal. This is a finite-sample diagnostic, not an implementation
   of all MH dimension consistency theorems or a confidence interval.
3. **Design and inversion.** Compare a finite bank of mask schedules at a fixed
   sample interval using the worst lower separation bound. The dimension proposal
   gives a suggested reading count; it cannot authorize inversion or rule it out.
   For the realized mask, build the terminal observation matrix from the specified
   nominal linear dynamics and sensor map. Verify separation in the entire ambient
   state space and solve the exact rational least-squares problem. If no positive
   separation was verified or the uncertainty bounds are missing, abstain.
4. **Forecast.** Begin at the last observed epoch, not the start of the delay
   window. Propagate the state bound, stop before the first lead exceeding the
   tolerance, and report a center and radius at every released lead. The output is
   a deterministic conditional error envelope, not a statistically calibrated
   confidence tube.

There is no interpolation, hidden-coordinate imputation, random-mask independence
assumption, or automatic proof that the physical dynamics or sensors match the
nominal model. The MH sample should be collected independently of the target
window when using it for design advice. In particular, do not feed overlapping
windows of one noisy trajectory into the repeated-measurement Gaussian route as
though they were independent groups. Geometry and dimension here refer to their
input representation, not automatically to the latent physical state. A support
bound or a good dimension proposal **never** overrides a singular terminal map.
If an independent state model verifies recovery, the geometry stage can abstain
without blocking that separate result. For nonlinear or learned maps, this version
does not issue a recovery guarantee; a sound verifier for that specific map and
valid model-error bounds would be needed.

## Inputs and guarantees

See [MODEL.md](MODEL.md) for field definitions, formulas and evidence requirements.
Numbers used for certification and propagation are JSON integers or rational
strings like `"3/5"` (decimal strings are also exact). No float certification:
the implementation uses rational operations and outward square-root bounds.
Only the dimension diagnostic uses floating point. Small exact examples are
the intended scope; this is not a high-dimensional production solver.

## Research sources

- U Jin Choi, [*Manifold Hypothesis: Conditional Certificates and Consistent
  Intrinsic Dimension Estimation*](https://arxiv.org/abs/2609.21311v2), v2:
  observation-space witness framework and repeated-measurement contract.
- U Jin Choi, [*A Takens Embedding under Stochastic Coordinate Erasure:
  Topological Reconstruction and Finite-Time Prediction*](https://arxiv.org/abs/2611.35444v1),
  v1: terminal-window convention, retained separation, and conditional error
  propagation. See the paper’s own [versioned reproducibility files](https://arxiv.org/src/2611.35444v1/anc).
- Béatrice Laurent and Pascal Massart, [*Adaptive estimation of a quadratic
  functional by model selection*](https://doi.org/10.1214/aos/1015957395),
  for the chi-square lower-tail inequality used in the variance calibration.

This repository is a new restricted integration, not the official source bundle
of either paper. It contains independent code and generated fixtures only.
