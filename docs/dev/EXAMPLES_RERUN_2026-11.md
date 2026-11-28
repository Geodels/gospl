# goSPL-examples rerun with the merged branch (perf/feat-merge), 4 MPI ranks, 2026-11-28

Apple M4 Max laptop, one example at a time, `mpirun -n 4`. Total = wall time of the run with set-up (mesh reading and distribution, solver set-up); step = median time of a step (the first not counted). Outputs were written outside goSPL-examples. Driver `run_examples.py`, comparison `compare_examples.py` (last output step vs the stored output), attribution `compare3.py` (in `docs/dev/fastscape/scripts/`).

## Run durations (4 ranks)

| Example | input | nodes | steps | total (min) | per step (s) | peak memory per rank (GB, rank 0 / others) |
|---|---|---|---|---|---|---|
| flow_direction | input-2ngb | 288467 | 100 | 1.2 | 0.65 | 1.7 / 1.6 |
| flow_direction | input-mfd | 288467 | 100 | 1.5 | 0.70 | 2.0 / 1.8 |
| flow_direction | input-sfd | 288467 | 100 | 0.8 | 0.34 | 1.7 / 1.5 |
| carbonate_atoll | input-east | 23064 | 600 | 2.2 | 0.19 | 1.2 / 1.2 |
| carbonate_atoll | input-erosion | 23064 | 600 | 2.5 | 0.21 | 1.2 / 1.2 |
| carbonate_atoll | input-nowaves | 23064 | 600 | 2.3 | 0.19 | 1.2 / 1.2 |
| carbonate_atoll | input-refraction | 23064 | 600 | 2.3 | 0.20 | 1.2 / 1.2 |
| carbonate_atoll | input-ring | 23064 | 600 | 2.5 | 0.22 | 1.2 / 1.3 |
| carbonate_atoll | input-sealevel | 23064 | 600 | 2.3 | 0.20 | 1.2 / 1.2 |
| carbonate_atoll | input-season | 23064 | 600 | 2.3 | 0.20 | 1.2 / 1.2 |
| carbonate_terraces | input-erosion10 | 2308 | 800 | 0.8 | 0.04 | 0.6 / 0.6 |
| carbonate_terraces | input-res050 | 8935 | 800 | 1.6 | 0.10 | 0.8 / 0.9 |
| carbonate_terraces | input-res100 | 2308 | 800 | 0.8 | 0.04 | 0.6 / 0.6 |
| carbonate_terraces | input-res200 | 676 | 800 | 0.5 | 0.03 | 0.6 / 0.6 |
| carbonate_terraces | input-stationary | 2308 | 800 | 0.8 | 0.04 | 0.6 / 0.6 |
| carbonate_terraces | input-sub_erosion10 | 2308 | 800 | 0.8 | 0.04 | 0.6 / 0.6 |
| carbonate_terraces | input-sub_reefonly | 2308 | 800 | 0.7 | 0.04 | 0.6 / 0.6 |
| carbonate_terraces | input-sub_waves | 2308 | 800 | 0.7 | 0.04 | 0.6 / 0.6 |
| carbonate_terraces | input-subsidence | 2308 | 800 | 0.8 | 0.04 | 0.6 / 0.6 |
| dual_lithology | input-dual | 52805 | 50 | 0.7 | 0.49 | 1.3 / 1.3 |
| dual_lithology | input-provenance | 52805 | 50 | 0.9 | 0.71 | 1.4 / 2.2 |
| escarpment_retreat | input-escarpment-oro | 104449 | 500 | 1.4 | 0.14 | 1.0 / 1.0 |
| escarpment_retreat | input-escarpment | 104449 | 500 | 0.9 | 0.08 | 1.0 / 0.9 |
| ferricrete_inversion | input | 32761 | 750 | 3.3 | 0.22 | 1.1 / 1.1 |
| glacial_erosion | input-glacier | 228573 | 20 | 0.5 | 0.82 | 1.6 / 1.4 |
| gravity_currents | input-failure | 52805 | 50 | 0.8 | 0.58 | 1.4 / 1.4 |
| gravity_currents | input-gravity | 52805 | 50 | 0.8 | 0.57 | 1.3 / 1.3 |
| gravity_currents | input-nogravity | 52805 | 50 | 0.7 | 0.49 | 1.3 / 1.3 |
| groundwater_geochem | input | 228573 | 20 | 2.1 | 5.46 | 2.1 / 2.2 |
| hillslope_channels | input-100 | 40401 | 600 | 0.4 | 0.02 | 0.6 / 0.6 |
| hillslope_channels | input-100_chan | 40401 | 600 | 0.4 | 0.02 | 0.7 / 0.7 |
| hillslope_channels | input-200 | 10201 | 600 | 0.2 | 0.01 | 0.6 / 0.6 |
| hillslope_channels | input-200_chan | 10201 | 600 | 0.2 | 0.01 | 0.6 / 0.6 |
| hillslope_channels | input-50 | 160801 | 600 | 0.9 | 0.07 | 1.0 / 0.9 |
| hillslope_channels | input-50_chan | 160801 | 600 | 0.9 | 0.06 | 1.2 / 1.2 |
| implicit_timestepping | input-1.25k | 290007 | 80 | 0.4 | 0.09 | 1.3 / 1.1 |
| implicit_timestepping | input-2.5k | 290007 | 40 | 0.4 | 0.09 | 1.2 / 1.0 |
| implicit_timestepping | input-500 | 290007 | 200 | 0.6 | 0.08 | 1.3 / 1.1 |
| implicit_timestepping | input-5k | 290007 | 20 | 0.3 | 0.10 | 1.3 / 1.1 |
| mixed_carbonate_clastic | input-clastic | 47672 | 100 | 1.3 | 0.53 | 2.4 / 2.3 |
| mixed_carbonate_clastic | input-gravity | 47672 | 100 | 2.6 | 1.13 | 2.6 / 2.7 |
| mixed_carbonate_clastic | input-mixed | 47672 | 100 | 2.2 | 0.90 | 2.5 / 2.8 |
| mixed_carbonate_clastic | input-nocontrol | 47672 | 100 | 2.1 | 0.85 | 2.5 / 2.6 |
| mixed_carbonate_clastic | input-sedrate | 47672 | 100 | 2.1 | 0.87 | 2.4 / 2.6 |
| mixed_carbonate_clastic | input-wavecontrol | 47672 | 100 | 2.2 | 0.95 | 2.5 / 2.5 |
| mixed_carbonate_clastic | input-waves | 47672 | 100 | 2.4 | 1.02 | 2.3 / 2.6 |
| soil_generation | input-river-soil | 228573 | 20 | 1.1 | 2.37 | 1.8 / 1.6 |
| stratigraphic_record | input-advect | 47672 | 50 | 0.5 | 0.42 | 0.8 / 0.9 |
| stratigraphic_record | input-strati | 47672 | 50 | 0.6 | 0.41 | 1.0 / 1.1 |
| stratigraphic_record | input-stratiG | 47672 | 50 | 0.7 | 0.47 | 1.1 / 1.1 |
| valley_ferricrete | input | 32761 | 750 | 3.0 | 0.20 | 1.0 / 1.1 |
| carbonate_global | input-carb | 473582 | 20 | 3.7 | 9.64 | 3.7 / 3.2 |
| carbonate_global | input-ccd_shallow | 473582 | 20 | 3.7 | 9.59 | 3.6 / 3.4 |
| carbonate_global | input-geochem | 473582 | 20 | 6.5 | 17.69 | 4.6 / 4.7 |
| carbonate_global | input-waves | 473582 | 20 | 4.0 | 10.33 | 3.7 / 3.4 |
| continental_flux | input-cont | 473582 | 20 | 1.5 | 3.69 | 2.4 / 2.1 |
| continental_geochem | input | 473582 | 20 | 5.0 | 13.47 | 3.3 / 3.0 |
| erodep_1My | input-mardep | 370830 | 20 | 1.5 | 3.48 | 3.2 / 2.0 |
| gravity_currents_global | input-failure | 370830 | 20 | 1.9 | 4.15 | 3.9 / 3.1 |
| gravity_currents_global | input-gravity | 370830 | 20 | 1.9 | 4.14 | 3.7 / 3.2 |
| gravity_currents_global | input-nogravity | 370830 | 20 | 1.7 | 3.83 | 3.8 / 3.2 |
| plate_mvt | input-global_plates | 658605 | 20 | 1.2 | 2.38 | 3.1 / 2.4 |
| carbonate_atoll | input-karst | 23064 | 600 | 2.3 | 0.20 | 1.1 / 1.2 |

Total for all 63 inputs: 100 min.


## Difference with the stored outputs (last output step)

Most stored outputs predate other changes on the feature branch (18 to 25 November; dual_lithology and stratigraphic_record July), so these differences mix the merge with those changes; see the attribution below.

| Example | input | nodes | steps | total (min) | per step (s) | erodep rms diff / ref rms | elev rms diff (m) | deposit ratio | erosion ratio |
|---|---|---|---|---|---|---|---|---|---|
| flow_direction | input-2ngb | 288467 | 100 | 1.2 | 0.65 | 6.9 % | 0.45 | 1.018 | 1.000 |
| flow_direction | input-mfd | 288467 | 100 | 1.5 | 0.70 | 8.7 % | 0.60 | 1.037 | 1.000 |
| flow_direction | input-sfd | 288467 | 100 | 0.8 | 0.34 | 9.1 % | 0.66 | 1.042 | 1.000 |
| carbonate_atoll | input-east | 23064 | 600 | 2.2 | 0.19 | 7.3 % | 5.39 | 0.976 | 1.019 |
| carbonate_atoll | input-erosion | 23064 | 600 | 2.5 | 0.21 | 6.2 % | 5.08 | 0.998 | 1.021 |
| carbonate_atoll | input-nowaves | 23064 | 600 | 2.3 | 0.19 | 7.9 % | 6.72 | 0.966 | 1.017 |
| carbonate_atoll | input-refraction | 23064 | 600 | 2.3 | 0.20 | 7.5 % | 5.56 | 0.979 | 1.018 |
| carbonate_atoll | input-ring | 23064 | 600 | 2.5 | 0.22 | 9.1 % | 7.72 | 0.954 | 1.019 |
| carbonate_atoll | input-sealevel | 23064 | 600 | 2.3 | 0.20 | 8.6 % | 4.22 | 0.976 | 1.019 |
| carbonate_atoll | input-season | 23064 | 600 | 2.3 | 0.20 | 8.4 % | 7.16 | 0.968 | 1.021 |
| carbonate_terraces | input-erosion10 | 2308 | 800 | 0.8 | 0.04 | 4.3 % | 2.71 | 1.019 | 1.000 |
| carbonate_terraces | input-res050 | 8935 | 800 | 1.6 | 0.10 | 3.6 % | 1.86 | 0.994 | 1.000 |
| carbonate_terraces | input-res100 | 2308 | 800 | 0.8 | 0.04 | 0.7 % | 0.35 | 1.000 | 1.000 |
| carbonate_terraces | input-res200 | 676 | 800 | 0.5 | 0.03 | 0.2 % | 0.11 | 0.999 | 1.000 |
| carbonate_terraces | input-stationary | 2308 | 800 | 0.8 | 0.04 | 1.8 % | 1.06 | 0.999 | 1.000 |
| carbonate_terraces | input-sub_erosion10 | 2308 | 800 | 0.8 | 0.04 | 2.9 % | 3.03 | 1.009 | 0.995 |
| carbonate_terraces | input-sub_reefonly | 2308 | 800 | 0.7 | 0.04 | 3.2 % | 3.07 | 0.994 | 1.050 |
| carbonate_terraces | input-sub_waves | 2308 | 800 | 0.7 | 0.04 | 5.0 % | 4.54 | 0.991 | 35.380 |
| carbonate_terraces | input-subsidence | 2308 | 800 | 0.8 | 0.04 | 2.0 % | 1.84 | 0.996 | 1.010 |
| dual_lithology | input-dual | 52805 | 50 | 0.7 | 0.49 | 3.3 % | 3.48 | 0.999 | 0.999 |
| dual_lithology | input-provenance | 52805 | 50 | 0.9 | 0.71 | 3.4 % | 2.95 | 1.004 | 1.000 |
| escarpment_retreat | input-escarpment-oro | 104449 | 500 | 1.4 | 0.14 | 5.9 % | 52.99 | - | 1.010 |
| escarpment_retreat | input-escarpment | 104449 | 500 | 0.9 | 0.08 | 5.6 % | 57.70 | - | 0.996 |
| ferricrete_inversion | input | 32761 | 750 | 3.3 | 0.22 | 54.3 % | 124.20 | 0.465 | 1.154 |
| glacial_erosion | input-glacier | 228573 | 20 | 0.5 | 0.82 | 1.7 % | 0.29 | 1.000 | 1.000 |
| gravity_currents | input-failure | 52805 | 50 | 0.8 | 0.58 | 2.8 % | 2.80 | 0.996 | 1.000 |
| gravity_currents | input-gravity | 52805 | 50 | 0.8 | 0.57 | 3.1 % | 3.10 | 1.000 | 1.000 |
| gravity_currents | input-nogravity | 52805 | 50 | 0.7 | 0.49 | 3.5 % | 3.70 | 0.999 | 1.000 |
| groundwater_geochem | input | 228573 | 20 | 2.1 | 5.46 | 12.1 % | 3.51 | 0.906 | 1.020 |
| hillslope_channels | input-100 | 40401 | 600 | 0.4 | 0.02 | 0.1 % | 3.04 | - | 1.000 |
| hillslope_channels | input-100_chan | 40401 | 600 | 0.4 | 0.02 | 0.0 % | 0.00 | - | 1.000 |
| hillslope_channels | input-200 | 10201 | 600 | 0.2 | 0.01 | 0.0 % | 0.00 | - | 1.000 |
| hillslope_channels | input-200_chan | 10201 | 600 | 0.2 | 0.01 | 0.0 % | 0.00 | - | 1.000 |
| hillslope_channels | input-50 | 160801 | 600 | 0.9 | 0.07 | 0.1 % | 3.47 | - | 1.000 |
| hillslope_channels | input-50_chan | 160801 | 600 | 0.9 | 0.06 | 0.0 % | 0.00 | - | 1.000 |
| implicit_timestepping | input-1.25k | 290007 | 80 | 0.4 | 0.09 | 0.0 % | 0.01 | - | 1.000 |
| implicit_timestepping | input-2.5k | 290007 | 40 | 0.4 | 0.09 | 0.0 % | 0.00 | - | 1.000 |
| implicit_timestepping | input-500 | 290007 | 200 | 0.6 | 0.08 | 0.1 % | 0.23 | - | 1.000 |
| implicit_timestepping | input-5k | 290007 | 20 | 0.3 | 0.10 | 0.0 % | 0.00 | - | 1.000 |
| mixed_carbonate_clastic | input-clastic | 47672 | 100 | 1.3 | 0.53 | 2.9 % | 3.23 | 0.998 | 1.000 |
| mixed_carbonate_clastic | input-gravity | 47672 | 100 | 2.6 | 1.13 | 10.9 % | 12.43 | 0.994 | 1.000 |
| mixed_carbonate_clastic | input-mixed | 47672 | 100 | 2.2 | 0.90 | 16.7 % | 19.76 | 0.990 | 1.002 |
| mixed_carbonate_clastic | input-nocontrol | 47672 | 100 | 2.1 | 0.85 | 1.1 % | 1.48 | 1.000 | 1.000 |
| mixed_carbonate_clastic | input-sedrate | 47672 | 100 | 2.1 | 0.87 | 17.2 % | 21.39 | 0.968 | 1.001 |
| mixed_carbonate_clastic | input-wavecontrol | 47672 | 100 | 2.2 | 0.95 | 18.3 % | 21.93 | 1.009 | 0.999 |
| mixed_carbonate_clastic | input-waves | 47672 | 100 | 2.4 | 1.02 | 10.6 % | 12.60 | 1.006 | 1.000 |
| soil_generation | input-river-soil | 228573 | 20 | 1.1 | 2.37 | 9.7 % | 3.15 | 0.887 | 1.013 |
| stratigraphic_record | input-advect | 47672 | 50 | 0.5 | 0.42 | 7.3 % | 4.62 | 0.990 | 0.992 |
| stratigraphic_record | input-strati | 47672 | 50 | 0.6 | 0.41 | 5.6 % | 4.67 | 1.005 | 1.000 |
| stratigraphic_record | input-stratiG | 47672 | 50 | 0.7 | 0.47 | 36.5 % | 10.64 | 0.824 | 1.010 |
| valley_ferricrete | input | 32761 | 750 | 3.0 | 0.20 | 4.5 % | 23.64 | 0.986 | 1.008 |
| carbonate_global | input-carb | 473582 | 20 | 3.7 | 9.64 | 3.7 % | 11.64 | 1.001 | 1.001 |
| carbonate_global | input-ccd_shallow | 473582 | 20 | 3.7 | 9.59 | 7.2 % | 18.01 | 1.000 | 1.000 |
| carbonate_global | input-geochem | 473582 | 20 | 6.5 | 17.69 | 5.0 % | 17.17 | 0.999 | 0.998 |
| carbonate_global | input-waves | 473582 | 20 | 4.0 | 10.33 | 3.6 % | 11.48 | 1.000 | 0.999 |
| continental_flux | input-cont | 473582 | 20 | 1.5 | 3.69 | 6.9 % | 48.65 | 1.001 | 1.001 |
| continental_geochem | input | 473582 | 20 | 5.0 | 13.47 | 12.5 % | 74.61 | 0.998 | 0.998 |
| erodep_1My | input-mardep | 370830 | 20 | 1.5 | 3.48 | 15.7 % | 45.95 | 0.967 | 0.968 |
| gravity_currents_global | input-failure | 370830 | 20 | 1.9 | 4.15 | 13.2 % | 35.61 | 0.967 | 0.968 |
| gravity_currents_global | input-gravity | 370830 | 20 | 1.9 | 4.14 | 15.9 % | 39.19 | 0.969 | 0.967 |
| gravity_currents_global | input-nogravity | 370830 | 20 | 1.7 | 3.83 | 13.6 % | 35.89 | 0.965 | 0.965 |
| plate_mvt | input-global_plates | 658605 | 20 | 1.2 | 2.38 | 21.3 % | 44.47 | 0.974 | 0.972 |
| carbonate_atoll | input-karst | 23064 | 600 | 2.3 | 0.20 | 12.7 % | 5.64 | 0.996 | 1.020 |

## Attribution: feature branch as it is vs merged branch (4 ranks)

| Example | input | feature vs stored: erodep rms % / elev rms m / deposit ratio | merged vs feature: erodep rms % / elev rms m / deposit ratio | merged time / feature time |
|---|---|---|---|---|
| carbonate_atoll | input-ring | 9.3 % / 7.96 / 0.954 | 5.7 % / 4.83 / 1.000 | 0.61 |
| dual_lithology | input-dual | 3.3 % / 3.48 / 0.999 | 0.0 % / 0.00 / 1.000 | 0.75 |
| ferricrete_inversion | input | 60.0 % / 137.29 / 0.959 | 47.1 % / 125.88 / 0.485 | 0.53 |
| flow_direction | input-sfd | 9.1 % / 0.66 / 1.042 | 0.2 % / 0.01 / 1.000 | 0.53 |
| groundwater_geochem | input | 12.3 % / 3.57 / 0.908 | 5.8 % / 1.70 / 0.998 | 0.73 |
| mixed_carbonate_clastic | input-mixed | 7.3 % / 8.56 / 0.989 | 10.8 % / 12.83 / 1.003 | 0.79 |
| mixed_carbonate_clastic | input-nocontrol | 4.1 % / 5.39 / 0.994 | 4.6 % / 6.03 / 1.006 | 0.83 |
| mixed_carbonate_clastic | input-sedrate | 27.1 % / 33.99 / 0.996 | 34.3 % / 43.30 / 0.972 | 0.80 |
| soil_generation | input-river-soil | 9.7 % / 3.13 / 0.895 | 5.4 % / 1.77 / 0.992 | 0.60 |
| stratigraphic_record | input-strati | 5.6 % / 4.67 / 1.005 | 0.0 % / 0.02 / 1.000 | 0.75 |
| stratigraphic_record | input-stratiG | 33.9 % / 9.87 / 0.870 | 31.4 % / 8.32 / 0.952 | 0.72 |
| valley_ferricrete | input | 4.0 % / 21.25 / 0.994 | 3.9 % / 20.82 / 0.992 | 0.50 |
| continental_geochem | input | 8.7 % / 56.99 / 0.992 | 12.2 % / 71.75 / 1.007 | 0.63 |
| erodep_1My | input-mardep | 15.7 % / 46.06 / 0.968 | 4.8 % / 16.38 / 0.999 | 0.54 |
| gravity_currents_global | input-gravity | 15.8 % / 38.64 / 0.969 | 2.6 % / 7.86 / 1.000 | 0.58 |
| plate_mvt | input-global_plates | 21.8 % / 45.60 / 0.975 | 9.7 % / 19.47 / 0.999 | 0.34 |

## Calibration: a round-off perturbation (GOSPL_FLOW_DAG=0) on the merged branch, 4 ranks

| Example | input | perturbation vs merged (erodep rms % / elev rms m / deposit ratio) | merged vs feature |
|---|---|---|---|
| groundwater_geochem | input | 5.8 % / 1.69 / 1.002 | 5.8 % / 1.70 / 0.998 |
| mixed_carbonate_clastic | input-mixed | 2.4 % / 2.84 / 1.000 | 10.8 % / 12.83 / 1.003 |
| continental_geochem | input | 13.5 % / 78.94 / 0.991 | 12.2 % / 71.75 / 1.007 |
| plate_mvt | input-global_plates | 1.1 % / 2.29 / 1.000 | 9.7 % / 19.47 / 0.999 |

Per-step check of the one-pass continental cascade on ferricrete_inversion (`probe_ex.py`,
both cascades from the same state at every step, 100 steps, up to 133 depressions): the
kept volumes are identical at every step. The 47 % difference of that example appears
only after 5 Myr (the dissection stage), as between the stored output and the feature
branch (60 %): it is the sensitivity of the dissection, not a cascade error.

## What the remaining merge differences come from

- **plate_mvt (9.7 %)**: the adaptive marine sub-steps (`picardDiff` 0.25, documented
  change). With `picardDiff: 0` (fixed 20 sub-steps, the feature-branch behaviour) the
  merged branch is within 3.0 % of the feature branch (round-off alone: 1.1 %).
- **mixed_carbonate_clastic/input-sedrate (34 %)**: sensitivity of the example
  (`picardDiff` has no effect: 0.0 %; the stored output and the feature branch already
  differ by 27 %).
- **mixed_carbonate_clastic/input-mixed (10.8 %)**: the composition of the marine
  deposit with several lithologies. With `GOSPL_OCEAN_SWEEP=0` (iterative marine
  cascade) the merged branch is within 2.7 % of the feature branch (round-off alone:
  2.4 %). The iterative cascade fills a cell's room pass by pass (material that arrives in
  fewer hops is kept first); the one-pass sweep keeps each lithology in proportion to the
  cell's total arrival over the step. Totals are identical (deposit ratio 1.000), but the
  deposited composition feeds the carbonate production (clastic supply control), so
  relief and stratigraphy diverge over 100 steps. Cost of the iterative cascade on this
  example: 141 s instead of 130 s at 4 ranks.
- groundwater_geochem, continental_geochem: within the round-off sensitivity of the
  examples (calibration above).
- ferricrete_inversion, stratigraphic_record/input-stratiG: sensitivity of the
  examples (the feature branch differs from the stored outputs by as much); the
  continental cascade is identical step by step (probe).

## Decision (2026-11-29)

With provenance or lithology columns the marine cascade stays the iterative one by
default (`_oceanSweepColumns` opts in to the one-pass sweep), so the deposited
composition is set as before (closer material first). The other differences are
deliberate (`picardDiff` 0.25) or within the sensitivity of the examples.


## Final runs in goSPL-examples (2026-11-29)

After the decision above, only the 29 inputs whose marine cascade carries provenance or
lithology columns can change: every input with provenance, or with dual lithology plus
extra lithologies, carbonate or pelagic sediment. They were rerun in place (4 ranks,
one at a time) with the final code; the other 34 inputs follow the same code path as
the 2026-11-28 run, whose outputs were copied into goSPL-examples (the replaced folders
are kept in `bench_feature/replaced_outputs/` of the worktree). The results notebooks
were then re-executed, and the run times are in each example's README and in the
goSPL-examples README (all 63 inputs: about 105 min on 4 ranks).

The column inputs against the feature branch before the merge (last output, erodep
rms difference / elevation rms / deposit ratio):

| Input | Final code vs feature branch | 2026-11-28 merged run vs feature branch |
|---|---|---|
| mixed_carbonate_clastic/input-mixed | 0.8 % / 0.92 m / 1.000 | 10.8 % / 12.83 m / 1.003 |
| mixed_carbonate_clastic/input-nocontrol | 0.0 % / 0.00 m / 1.000 | 4.6 % / 6.03 m / 1.006 |
| mixed_carbonate_clastic/input-sedrate | 0.7 % / 0.94 m / 1.000 | 34.3 % / 43.30 m / 0.972 |
| carbonate_atoll/input-ring | 5.8 % / 4.90 m / 0.998 | 5.7 % / 4.83 m / 1.000 |
| continental_geochem/input | 10.7 % / 63.15 m / 1.010 | 12.2 % / 71.75 m / 1.007 |

The iterative cascade brings the mixed carbonate-clastic examples back to the feature
branch; atoll ring and continental_geochem keep the differences they had before (the
sensitivity of the examples). Against the 2026-11-28 merged run, the other column
inputs differ by 0 to 15 % (erodep rms), deposit ratios 0.99 to 1.03, run times within
-1 to +20 % (the iterative cascade).

**Run-to-run reproducibility.** Two runs of a column-free input with the same code
(`dual_lithology/input-dual`, 4 ranks) are NOT bitwise identical: they differ by ~1e-10 m
after a few steps and by mm later, through knife-edge events. The source is the flat
flexure (`method: fem`), a parallel direct solve (MUMPS; SuperLU_dist too) whose
dynamic scheduling changes the rounding: without the `flexure` block four runs of 10
steps were identical, with it three of four differed; np=1 is reproducible, with or
without a fixed `PYTHONHASHSEED`. The feature branch before the merge behaves the same.
Recorded in `AGENTS.md` (Known bugs); probe: `scripts/det_probe.py`. So the comparisons of
this record at np=4 have a noise floor for the examples with flat flexure, and the
copied column-free outputs are as valid as a fresh run.
