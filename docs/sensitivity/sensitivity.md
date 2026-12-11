# pssdsim parameter sensitivity and robustness

> The model is **uncalibrated**: its parameters are set by hand, not fitted to data. This analysis shows how much its results depend on those choices. It is not evidence about any treatment.

- Base subgroup: `mixed_severe`, trigger drug: `olanzapine`, exposure 90 days, untreated follow-up 365 days
- Every parameter in `PatientParameters` multiplied by a factor in [1/2, 2] (log-uniform)
- Morris screening: 20 trajectories, 4 levels; Monte Carlo: 300 joint samples; seed 7
- Only PatientParameters were perturbed. Fixed coupling coefficients and Hill thresholds in mechanisms.derivatives were held constant.

## Nominal parameters

- `untreated_health`: 0.2551
- `locked`: 1.0
- `protocol_durable_health`: 0.9987
- `protocol_durable`: 1.0

## Monte Carlo: how robust are the headline behaviours?

- Share of parameter samples that stay locked (health < 0.6 after 365 untreated days): **93%**
- Untreated health quantiles: `{'p05': 0.1479, 'p25': 0.2094, 'p50': 0.2784, 'p75': 0.3905, 'p95': 0.9008}`
- Among locked samples, share where the current best evolved protocol still gives a durable simulated response (health >= 0.85, E <= 0.25, 90 days after stopping): **72%**
- Durable health quantiles among locked samples: `{'p05': 0.1477, 'p25': 0.2303, 'p50': 0.9958, 'p75': 0.9989, 'p95': 0.9998}`

## Morris screening: Which parameters decide lock-in (untreated health)

`mu*` is the mean absolute change in the output for a full-range move of the parameter; `mu` keeps the sign; a `sigma` comparable to `mu*` means the effect depends on other parameters.

| Parameter | mu* | mu | sigma |
|---|---|---|---|
| `feedback_gain` | 0.575 | -0.575 | 0.341 |
| `epigenetic_stickiness` | 0.235 | -0.235 | 0.312 |
| `k_rec_N` | 0.183 | +0.183 | 0.259 |
| `gut_vulnerability` | 0.118 | -0.118 | 0.197 |
| `srd5a_vulnerability` | 0.098 | -0.098 | 0.070 |
| `k_clear_C` | 0.092 | +0.092 | 0.142 |
| `htr2c_risk` | 0.072 | -0.072 | 0.128 |
| `k_clear_I` | 0.071 | +0.071 | 0.129 |
| `k_rec_R` | 0.051 | +0.051 | 0.021 |
| `reward_vulnerability` | 0.044 | -0.044 | 0.022 |
| `k_clear_E` | 0.043 | +0.043 | 0.085 |
| `k_clear_H` | 0.043 | +0.043 | 0.071 |
| `vascular_vulnerability` | 0.029 | -0.029 | 0.011 |
| `k_rec_V` | 0.028 | +0.028 | 0.011 |
| `k_rec_P` | 0.025 | +0.025 | 0.017 |
| `neuropathy_vulnerability` | 0.020 | -0.020 | 0.013 |

## Morris screening: Which parameters decide the protocol's durable health

`mu*` is the mean absolute change in the output for a full-range move of the parameter; `mu` keeps the sign; a `sigma` comparable to `mu*` means the effect depends on other parameters.

| Parameter | mu* | mu | sigma |
|---|---|---|---|
| `feedback_gain` | 0.748 | -0.748 | 0.620 |
| `htr2c_risk` | 0.245 | -0.245 | 0.488 |
| `k_clear_H` | 0.182 | +0.182 | 0.426 |
| `gut_vulnerability` | 0.129 | -0.129 | 0.358 |
| `epigenetic_stickiness` | 0.127 | -0.127 | 0.368 |
| `k_rec_R` | 0.126 | +0.126 | 0.358 |
| `k_clear_I` | 0.118 | +0.118 | 0.338 |
| `reward_vulnerability` | 0.071 | -0.071 | 0.257 |
| `k_clear_C` | 0.063 | +0.063 | 0.252 |
| `k_rec_N` | 0.062 | +0.062 | 0.255 |
| `srd5a_vulnerability` | 0.011 | -0.011 | 0.020 |
| `k_rec_P` | 0.010 | +0.010 | 0.007 |
| `vascular_vulnerability` | 0.009 | -0.009 | 0.013 |
| `k_rec_V` | 0.008 | +0.008 | 0.011 |
| `k_clear_E` | 0.006 | +0.006 | 0.011 |
| `neuropathy_vulnerability` | 0.006 | -0.006 | 0.009 |

## How to read this

- If lock-in holds only in a narrow band of parameters, the model's central claim (persistence as a stable stuck state) rests on the parameter choices, not on data.
- Parameters with the largest `mu*` are the ones calibration data must pin down first.
- A protocol that fails across much of parameter space was tuned to the assumed parameters and should not be read as a robust prediction.
