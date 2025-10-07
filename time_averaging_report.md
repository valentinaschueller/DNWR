---
marp: true
footer: 'What is the impact of time-averaging on the DNWR convergence rate?'
theme: core
paginate: true
---

# What is the impact of time-averaging on the DNWR convergence rate?

Valentina Schüller, 2025-10-06

---

Code based on Peter's & Azahar's DNWR code, available [here].

- material parameters: air-water, air-ice, air-snow
- grid sizes as in climate codes, $\Delta x=1m, L=50m$, DNWR with $\theta=1$
- time step setups:
  1. $\mathcal{T}=1h, \Delta t_1 = \Delta t_2 = \mathcal{T}$
  2. $\mathcal{T}=60s, \Delta t_1 = \Delta t_2 = \mathcal{T}$
  3. $\mathcal{T}=1h, \Delta t_1 = 60s, \Delta t_2 = 600s$, linear interpolation
  4. $\mathcal{T}=1h, \Delta t_1 = 60s, \Delta t_2 = 600s$, time-averaging
- compute theoretical convergence rate based on setup 1
- compute error w.r.t. monolithic solve with $\mathcal{T}=1h,\Delta t=60s$

[here]: https://github.com/valentinaschueller/DNWR/tree/time-averaging
---

To generate plots:

```bash
> mamba create -n dnwr python=3.6
> mamba activate dnwr
> mamba install numpy matplotlib scipy mpi4py
> python DNWR_IE.py
```

---

# Air-Water

![width:600px center](air_water_time_averaging_comparison.png)

---

# Air-Ice

![width:600px center](air_ice_time_averaging_comparison.png)

---

# Air-Snow

![width:600px center](air_snow_time_averaging_comparison.png)

---

# Air-Water

![width:600px center](air_water_conv_rate_averaging.png)

---

# Air-Ice

![width:600px center](air_ice_conv_rate_averaging.png)

---

# Air-Snow

![width:600px center](air_snow_conv_rate_averaging.png)

---

# Error for the different cases

| Setup                  | Air-Water | Air-Ice | Air-Snow |
|------------------------|-----------|---------|----------|
| Error one step, T=1h:  | 1.01      | 1.09    | 1.04     |
| Error T=1h, MR + lin.: | 0.041     | 0.083   | 0.063    |
| Error T=1h, MR + avg.: | 0.048     | 0.108   | 0.075    |

---

# Conclusions?

- fast DNWR convergence in all cases, linear convergence regime
- linear interpolation gives similar convergence speed compared to using one step (*slightly* slower)
- time-averaging decreases the observed convergence rate
- error of using linear interpolation and averaging is comparable
