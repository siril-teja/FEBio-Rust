### Rust solver regression (2 threads, tol 1e-09)

| model | dofs | iters P/R | refs P/R | lin. solver time P/R (s) | max rel. Δu | QoI Δ ROM/IDP/facet | IDP, max facet force (Rust) | bitwise repeat P/R, Rust 1T=nT | result |
|---|---:|---|---|---|---:|---|---|---|---|
| hex8_bfgs | 1715 | 18/18 | 5/5 | 0.037/0.031 | 2.5e-16 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_newton_mr | 1715 | 16/16 | 16/16 | 0.061/0.06 | 3.5e-16 | –/–/– | – | yes/yes/yes | ✅ |
| hex20_newton | 2095 | 15/15 | 15/15 | 0.097/0.101 | 2.0e-14 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_nonsymmetric | 1715 | 18/18 | 5/5 | 0.054/0.055 | 2.8e-16 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_fiber_mixture | 1715 | 15/15 | 15/15 | 0.056/0.06 | 2.0e-15 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_follower_pressure | 1715 | 30/30 | 5/5 | 0.036/0.036 | 8.6e-17 | –/–/– | – | yes/yes/yes | ✅ |
| hex20_follower_pressure | 968 | 23/23 | 23/23 | 0.09/0.043 | 3.8e-16 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_prestrain | 1715 | 19/19 | 5/5 | 0.032/0.03 | 2.9e-16 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_prestrain_uncoupled | 1715 | 17/17 | 17/17 | 0.057/0.053 | 4.0e-16 | –/–/– | – | yes/yes/yes | ✅ |
| shell_quad4 | 864 | 48/48 | 8/8 | 0.019/0.015 | 2.5e-13 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_tied_lagmult | 725 | 15/15 | 15/15 | 0.071/0.018 | 2.0e-13 | –/–/– | – | yes/yes/yes | ✅ |
| hex8_joint_lagmult | 536 | 21/21 | 21/21 | 0.076/0.023 | 4.1e-10 | –/–/– | – | yes/yes/yes | ✅ |
| fsu_flex_contact | 3471 | 24/24 | 5/5 | 0.12/0.038 | 4.8e-13 | 0e+00/0e+00/0e+00 | 0.1375; 0 | yes/yes/yes | ✅ |
| fsu_ar_contact | 3471 | 31/31 | 6/6 | 0.169/0.074 | 3.7e-13 | 0e+00/0e+00/0e+00 | 0.08342; 128.5 | yes/yes/yes | ✅ |
| fsu_ar_sliding2 | 3471 | 33/33 | 6/6 | 0.168/0.078 | 3.8e-13 | 0e+00/0e+00/0e+00 | 0.07936; 131.6 | yes/yes/yes | ✅ |
| fsu_friction_nonsym | 3471 | 54/54 | 8/8 | 0.316/0.168 | 3.8e-13 | 0e+00/0e+00/0e+00 | 0.08457; 124.6 | yes/yes/yes | ✅ |
| fsu_biphasic | 4316 | 20/20 | 5/5 | 0.538/0.114 | 5.6e-12 | 0e+00/0e+00/0e+00 | 0.1195; 0 | yes/yes/yes | ✅ |
