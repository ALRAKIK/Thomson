# Thomson benchmark: before (main) vs after (this branch)

cores: 4  |  'after' threads: [1, 2, 4]

## Timing (fixed number of steps; tol never reached)

| input | steps | before 1T (s) | after 1T (s) | after 4T (s) | speed-up 1T | speed-up 4T | max dE, first 10 steps |
|---|---|---|---|---|---|---|---|
| t2d_N0100_K1 | 200 | 0.239 | 0.034 | 0.020 | 7.0x | 12.2x | 2.3e-12 |
| t2d_N0400_K1 | 200 | 4.402 | 0.378 | 0.150 | 11.6x | 29.3x | 1.5e-10 |
| t3d_N0064_K1 | 200 | 0.169 | 0.142 | 0.049 | 1.2x | 3.5x | 2.3e-13 |
| t3d_N0128_K1 | 200 | 0.745 | 0.199 | 0.070 | 3.7x | 10.6x | 1.8e-12 |
| t3d_N0128_K6 | 200 | - | 0.292 | 0.095 | - | - | - |
| t3d_N0256_K1 | 200 | 3.160 | 0.360 | 0.141 | 8.8x | 22.5x | 1.1e-11 |
| t3d_N0512_K1 | 200 | 14.006 | 1.164 | 0.538 | 12.0x | 26.0x | 2.2e-11 |
| t3d_N0512_K6 | 200 | - | 1.933 | 0.748 | - | - | - |

The old optimiser (Hessian-CG, no line search) is chaotic from a random start:
both builds agree to ~1e-13 for the first ~20 steps, then round-off differences grow.
So only the first steps are compared, and long runs may end in different minima.

## Checks (same answers)

| input | E before | E after | steps b/a | negative Hessian eigenvalues b/a |
|---|---|---|---|---|
| c_bcc_N0128 | 3580.9845293466715 | 3580.9845293469052 | 0/0 | 0/0 |
| c_fcc_N0256 | 14545.1706150825303 | 14545.1706150869941 | 0/0 | 0/0 |
| c_opt2d_N0030 | 237.8932936038541 | 237.8932936038540 | 261/177 | 0/0 |
| c_opt3d_N0032 | 209.4716158959029 | 209.4716158959027 | 1904/1080 | 0/0 |
| c_sc_N0216 | 10333.1850322299197 | 10333.1850322287955 | 0/0 | 147/147 |
