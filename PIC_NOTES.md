\# PIC Algorithm Notes

This note documents the equations actually implemented by the PIC solver in
`include/solver_pic.h` and `src/Parameters.cpp`. SI units throughout.

## 1. Coordinates and parameters

The PIC simulates the perturbed gyrokinetic equation on the ballooning angle
`η ∈ [-L, L]` with periodic boundary, `npoints` cells of width
`Δη = 2L / npoints` (`solver_pic.h:73`).

Input parameters used by the PIC path (`Parameters.cpp:36`):

- `q`, `shat`, `R`, `vt ≡ v_ti`, `epsilon_n`, `theta`, `length=L`
- `tau = T_i / T_e`
- `b_theta = (k_θ ρ_i)^2`
- `eta_i = L_n/L_Ti`, `eta_e = L_n/L_Te`
- `beta_e = μ₀ n₀ T_e / B²`
- `omega_d_coeff` — multiplicative scan factor

Derived in `Parameters.cpp:62`:

```
ω*_i  = -(√b_θ · v_ti) / (ε_n R)
ω*_e  = -τ · ω*_i
ω̄_d   = 2 ε_n ω*_i · ω_d_coeff
```

For kinetic electrons (`Parameters.cpp:73`):

```
v_te = v_ti · √(τ · m_i/m_e) = vt · √(tau · mass_ratio)
```

## 2. Normalization

The code uses

```
δφ̂ = e δφ / T_i
δa∥ = e v_ti δA∥ / T_i             (no c factor, SI)
ω̂   = ω · (R/v_ti)                 (frequencies in v_ti/R)
```

so the EM combination that drives particles is the standard

```
δχ = δφ - (v∥ / v_ti) · δa∥
```

implemented at `solver_pic.h:129-138` and used in `solver_pic.h:153-159`.

## 3. δf decomposition

Each species s has full distribution `F_s = F_{Ms} + δf_s`. Markers carry the
complex weight `w` representing `δf_s` divided by the marker sampling density
`g_s` (`solver_pic.h:308`, p_weight = F_M / g normalised by domain length at
`solver_pic.h:344`).

Marker species data are stored in `MarkerExtra` (`solver_pic.h:35`), which
records per-species:

- `is_electron`, `include_flr` (false for electrons)
- `thermal_speed` (v_ti for ions, v_te for electrons)
- `density_field_scale`, `parallel_current_field_scale`
- `magnetic_drift_frequency_scale`
- `velocity_dependence_of_magnetic_drift_frequency` ≡ `(v∥² + ½v⊥²)/(2 v_ts²)`
- `diamagnetic_drift_frequency` ≡ `ω*_s · [1 + η_s ((v∥² + v⊥²)/(2 v_ts²) - 3/2)]`

These are filled by species in `solver_pic.h:319-332`:

| field                           | ion           | electron        |
|---------------------------------|---------------|-----------------|
| `density_field_scale`           | 1             | 1               |
| `parallel_current_field_scale`  | 1             | 1               |
| `magnetic_drift_frequency_scale`| 1             | ω*_e/ω*_i = -τ  |
| `diamagnetic_frequency_base`    | ω*_i          | ω*_e            |
| `eta_gradient`                  | η_i           | η_e             |
| FLR                             | yes           | no (J0=1, J1=0) |

## 4. Marker equations of motion

Each marker carries `(η, v∥, v⊥, w)` (`solver_pic.h:22`). Phase-space coords
evolve trivially (gyrokinetic ordering, magnetic moment conserved):

```
dη/dt   = v∥ / (q R)                       (solver_pic.h:184)
dv∥/dt  = 0                                 (v∥ stored as const)
dv⊥/dt  = 0                                 (v⊥ stored as const)
```

The weight evolves with the linearised δf equation. Define the local FLR
factor and its derivative (per species, only ions when `include_flr=true`):

```
x⊥  = v⊥ / v_ts
b̂   = √(b_θ · (1 + (ŝ η)²))
J0  = J0(x⊥ b̂)                             (solver_pic.h:117 / :402)
dJ0 = -b_θ ŝ² x⊥ η · J1(x⊥ b̂) / b̂          (solver_pic.h:118-122)
```

For electrons `J0 = 1`, `dJ0 = 0`.

The drift-frequency factors:

```
ω_d(η, S)        = S · ω̄_d · (cos η + ŝ η sin η)              (solver_pic.h:509)
∫ω_d dt(η, v∥, S)= (qR/v∥) · S · ω̄_d
                    · (sin η · (1+ŝ) - ŝ η cos η)               (solver_pic.h:514)
```

where `S = magnetic_drift_frequency_scale` (1 for ions, -τ for electrons).

The drift-center pull-back operator is

```
T_dc = exp(-i · ∫ω_d dt(η, v∥, S) · ω_dv)                       (solver_pic.h:128)
```

with `ω_dv = (v∥² + ½v⊥²)/(2 v_ts²)`.

### 4a. Weight equation, drift-centre form (`drift_center_transformation_switch=true`)

For each marker, the code first forms the ion-normalized field response

```text
δχ_code = e (δφ - v∥ δA∥) / T_i
```

Then the species-specific field entering the weight equation is

```text
δχ_s = δχ_code                      (ions)
δχ_s = δχ_code / τ                  (electrons, since τ = T_e/T_i)
```

so `solver_pic.h:143-149` is applied to `δχ_s` and `∂_η δχ_s`:

```
dw/dt = p_weight · T_dc*
        · { i · [ω_*s - ω_d ω_dv] · J0 · δχ_s
            - (v∥ / qR) · [J0 · ∂_η δχ_s + dJ0 · δχ_s] }
```

with `δχ = δφ - (v∥/v_ti) δa∥` evaluated by linear interpolation on the
grid (`solver_pic.h:520-535`), `∂_η δχ` by centred differences with the same
shape function (`solver_pic.h:528-542`).

### 4b. Weight equation, no-pullback form (`drift_center_transformation_switch=false`)

`solver_pic.h:151-159`:

```
dw/dt = -i · w · ω_d · ω_dv
        + p_weight · { i · [ω_*s - ω_d ω_dv] · J0 · δχ_s
                       - (v∥ / qR) · [J0 · ∂_η δχ_s + dJ0 · δχ_s] }
```

## 5. Field equations

Charge-density and parallel-current moments are deposited with linear shape
functions (`solver_pic.h:412-420`). For each marker:

```
den  = J0 · w · T_dc            if drift-centre on, else J0 · w
ρ̂_s   ← density_scale_s · den
ĵ∥_s  ← parallel_scale_s · (v∥ / v_ti) · den
```

For kinetic electrons, `den` already carries the electron response through the
electron-normalized pusher (`δχ_e = δχ_code / τ`), so the density operator does
not introduce another `1/τ` factor. In the PIC sign convention used here, the
electron sign is carried by `w_e` itself.

The code keeps `v_ti` in the explicit deposit formula for **all** species
(`solver_pic.h:404`), and `den` already represents the electron kinetic
response, so there is no extra temperature prefactor in the current operator:

```
parallel_current_field_scale,e = 1
=> ĵ∥,e = (v∥ / v_ti) · den
```

This correction is required for the kinetic-electron benchmark to remain
bounded.

After reduction over particles (`solver_pic.h:485-501`), the field equations
on the grid are:

### Quasineutrality (`solver_pic.h:555`)

Adiabatic-electron model (`kinetic_electron=false`):

```
(1 + 1/τ - Γ₀(b_i)) · δφ̂(η_i) · Δη  =  Σ_p J0_p w_p · S_i(η_p)
```

Drift-kinetic-electron model (`kinetic_electron=true`):

```
(1 - Γ₀(b_i)) · δφ̂(η_i) · Δη  =  Σ_p [J0_i w_i δ_{si=ion}
                                       + w_e δ_{si=elec}]
                                  · S_i(η_p)
```

with `Γ₀(b) = I₀(b) e^{-b}` and `b(η_i) = b_θ (1 + (ŝ η_i)²)`
(`solver_pic.h:543`).

### Ampère, parallel (`solver_pic.h:576`)

For `beta_e ≠ 0`:

```
-(2 τ / β_e) · b(η_i) · δa∥(η_i) · Δη
   =  Σ_p (v∥/v_ti) · J0_p w_p · S_i(η_p)         (ions, scale = 1)
    + Σ_p (v∥/v_ti) · w_p · S_i(η_p)              (electrons, no FLR)
```

The local Fourier interpretation is `k_⊥² δA∥ = μ₀ δJ∥` with
`k_⊥² = b · k_θ² / b_θ = (k_θ²)(1 + (ŝη)²)`.

For `beta_e = 0`, `δa∥ ≡ 0` and the EM term in `δχ` is skipped
(`solver_pic.h:131`).

## 6. Time integration

`Integrator` (`solver_pic.h:620`) uses a 3-stage explicit RK with adaptive
step (`solver_pic.h:649`). Per stage:

1. `put_velocity(intermediate_k)` — compute `dw/dt` at current state
2. `update(velocity_combination, dt_k)` —
   - advance positions: `η ← η + v∥ Δt / (qR)`,
     periodic in `[-L, L]` (`solver_pic.h:184, :609`)
   - advance weights: `w ← w + velocity · Δt`
   - re-solve fields from updated weights

## 7. Diagnostics

The growth rate and frequency are extracted from the time series of `‖δφ‖`
and `δφ` (`solver_pic.h:611` / `main.cpp:111`):

```
γ ≈ slope of ln ‖δφ(t)‖ over the second half of the run
ω ≈ π · (Npeaks - 1) / (t_last_peak - t_first_peak)
```

Output writes `δφ` only in the electrostatic case and `[δφ; δa∥]`
concatenated when EM (`solver_pic.h:233-242`).

## 8. Known issues / open points

1. **Electron CFL.** With `kinetic_electron=true`, electron markers sample
   `v∥ ~ v_te = v_ti √(τ m_i/m_e) ≈ 43 v_ti` for `m_i/m_e = 1836`, but the
   global `time_step` from input is unchanged. The streaming term
   `v∥ Δt / (qR)` becomes large. Possible fixes: per-species sub-cycling,
   implicit electron parallel motion, or a reduced electron mass ratio for
   benchmarking.

2. **Electron parallel-current normalization.** The current deposit uses the
   common explicit factor `v∥/v_ti` for all species. Since the electron weight
   already carries the electron response through the kinetic equation, the
   current operator should not add an extra `1/τ` factor. Using `v_ti/v_te`
   or `1/τ` here would undercount the electron current.

3. **Electron diamagnetic / drift scaling.** `ω*_e = -τ ω*_i` and
   `magnetic_drift_frequency_scale_e = -τ` are taken directly from
   `Parameters.cpp:63`. These need to be cross-checked against the eigen
   solver's electron block (`solver.h:476-498`, `Parameters.cpp:186`).
