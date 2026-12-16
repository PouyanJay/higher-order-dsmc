# Every speed measured on a graphics processor

Written by `paper/speeds.py` from the files under `results/gpu`. The two columns "over" say how many times faster a method is than Bird's scheme made in batches, at the best of the steps that were timed, and than Bird's scheme with one thread to a cell.

## A: one cell, by its size (H100)

one cell, Maxwell molecules: 1e+06 particles in 1 cell of 1000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 0.4372 | 0.00 | 1.00 |  | 1.3% |
| Bird, in batches | 0.1 | 0.002024 | 1.00 | 216.01 |  | 15.2% |
| Nanbu | 0.1 | 0.0003068 | 6.60 | 1425.27 |  | 18.1% |
| H-DSMC, 2nd order | 0.1 | 0.0004107 | 4.93 | 1064.71 |  | 14.7% |
| H-DSMC, 3rd order | 0.1 | 0.0005582 | 3.63 | 783.34 |  | 12.5% |
| Nanbu, a step in 16 parts | 0.1 | 0.002633 | 0.77 | 166.08 |  | 3.1% |
| Nanbu, a step in 160 parts | 0.1 | 0.02507 | 0.08 | 17.44 |  | 0.5% |
| Bird, a thread to a cell | 0.3 | 0.4366 | 0.00 | 1.00 |  | 0.4% |
| Bird, in batches | 0.3 | 0.0006285 | 1.00 | 694.62 |  | 4.1% |
| Nanbu | 0.3 | 0.0001429 | 4.40 | 3055.59 |  | 5.6% |
| H-DSMC, 2nd order | 0.3 | 0.0001598 | 3.93 | 2731.88 |  | 4.4% |
| H-DSMC, 3rd order | 0.3 | 0.0001825 | 3.44 | 2392.44 |  | 4.3% |
| Nanbu, a step in 16 parts | 0.3 | 0.0008712 | 0.72 | 501.10 |  | 1.8% |
| Nanbu, a step in 160 parts | 0.3 | 0.008349 | 0.08 | 52.29 |  | 0.4% |
| Bird, a thread to a cell | 0.5 | 0.4366 | 0.00 | 1.00 |  | 0.1% |
| Bird, in batches | 0.5 | 0.0003742 | 1.00 | 1166.62 |  | 1.6% |
| Nanbu | 0.5 | 0.0001088 | 3.44 | 4013.22 |  | 2.3% |
| H-DSMC, 2nd order | 0.5 | 0.0001178 | 3.18 | 3705.94 |  | 2.9% |
| H-DSMC, 3rd order | 0.5 | 0.0001271 | 2.94 | 3434.29 |  | 3.0% |
| Nanbu, a step in 16 parts | 0.5 | 0.0005468 | 0.68 | 798.38 |  | 1.5% |
| Nanbu, a step in 160 parts | 0.5 | 0.005223 | 0.07 | 83.59 |  | 0.2% |

one cell, Maxwell molecules: 1e+07 particles in 1 cell of 10000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 5.46 | 0.00 | 1.00 |  | 0.1% |
| Bird, in batches | 0.1 | 0.003862 | 1.00 | 1413.63 |  | 2.2% |
| Nanbu | 0.1 | 0.00158 | 2.44 | 3454.44 |  | 1.3% |
| H-DSMC, 2nd order | 0.1 | 0.001537 | 2.51 | 3552.35 |  | 0.1% |
| H-DSMC, 3rd order | 0.1 | 0.001636 | 2.36 | 3336.64 |  | 1.4% |
| Nanbu, a step in 16 parts | 0.1 | 0.002966 | 1.30 | 1840.58 |  | 7.1% |
| Nanbu, a step in 160 parts | 0.1 | 0.02622 | 0.15 | 208.23 |  | 0.7% |
| Bird, a thread to a cell | 0.3 | 5.459 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.3 | 0.003152 | 1.00 | 1732.09 |  | 0.5% |
| Nanbu | 0.3 | 0.001277 | 2.47 | 4274.47 |  | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.001332 | 2.37 | 4099.50 |  | 0.1% |
| H-DSMC, 3rd order | 0.3 | 0.001347 | 2.34 | 4053.58 |  | 0.3% |
| Nanbu, a step in 16 parts | 0.3 | 0.001501 | 2.10 | 3636.53 |  | 0.2% |
| Nanbu, a step in 160 parts | 0.3 | 0.00877 | 0.36 | 622.50 |  | 0.5% |
| Bird, a thread to a cell | 0.5 | 5.459 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.003116 | 1.00 | 1751.87 |  | 0.5% |
| Nanbu | 0.5 | 0.001237 | 2.52 | 4413.80 |  | 0.1% |
| H-DSMC, 2nd order | 0.5 | 0.001272 | 2.45 | 4292.94 |  | 0.3% |
| H-DSMC, 3rd order | 0.5 | 0.001283 | 2.43 | 4256.37 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.5 | 0.001519 | 2.05 | 3594.61 |  | 0.1% |
| Nanbu, a step in 160 parts | 0.5 | 0.004994 | 0.62 | 1093.21 |  | 0.5% |

one cell, Maxwell molecules: 1e+08 particles in 1 cell of 100000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 55.26 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.1 | 0.04004 | 1.00 | 1380.02 |  | 0.5% |
| Nanbu | 0.1 | 0.01405 | 2.85 | 3932.62 |  | 0.5% |
| H-DSMC, 2nd order | 0.1 | 0.01432 | 2.80 | 3858.87 |  | 0.3% |
| H-DSMC, 3rd order | 0.1 | 0.01442 | 2.78 | 3831.08 |  | 0.2% |
| Nanbu, a step in 16 parts | 0.1 | 0.01702 | 2.35 | 3246.22 |  | 0.5% |
| Nanbu, a step in 160 parts | 0.1 | 0.0316 | 1.27 | 1748.71 |  | 1.4% |
| Bird, a thread to a cell | 0.3 | 55.26 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.3 | 0.039 | 1.00 | 1416.90 |  | 0.2% |
| Nanbu | 0.3 | 0.01365 | 2.86 | 4048.32 |  | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.01373 | 2.84 | 4023.93 |  | 0.2% |
| H-DSMC, 3rd order | 0.3 | 0.01383 | 2.82 | 3996.24 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.01502 | 2.60 | 3678.25 |  | 0.0% |
| Nanbu, a step in 160 parts | 0.3 | 0.01765 | 2.21 | 3131.28 |  | 0.1% |
| Bird, a thread to a cell | 0.5 | 54.96 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.04027 | 1.00 | 1364.68 |  | 0.6% |
| Nanbu | 0.5 | 0.01356 | 2.97 | 4052.51 |  | 0.0% |
| H-DSMC, 2nd order | 0.5 | 0.01354 | 2.97 | 4059.30 |  | 0.1% |
| H-DSMC, 3rd order | 0.5 | 0.01369 | 2.94 | 4013.47 |  | 0.0% |
| Nanbu, a step in 16 parts | 0.5 | 0.01446 | 2.79 | 3801.95 |  | 0.1% |
| Nanbu, a step in 160 parts | 0.5 | 0.01867 | 2.16 | 2943.91 |  | 0.1% |

one cell, Maxwell molecules: 1e+09 particles in 1 cell of 1000000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 552.4 | 0.00 | 1.00 |  | 0.3% |
| Bird, in batches | 0.1 | 0.3979 | 1.00 | 1388.00 |  | 0.2% |
| Nanbu | 0.1 | 0.1402 | 2.84 | 3938.90 |  | 0.0% |
| H-DSMC, 2nd order | 0.1 | 0.1403 | 2.84 | 3936.27 |  | 0.0% |
| H-DSMC, 3rd order | 0.1 | 0.1405 | 2.83 | 3930.06 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.1 | 0.1454 | 2.74 | 3798.84 |  | 0.1% |
| Nanbu, a step in 160 parts | 0.1 | 0.1752 | 2.27 | 3152.77 |  | 0.3% |
| Bird, a thread to a cell | 0.3 | 555.4 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.3 | 0.4079 | 1.00 | 1361.37 |  | 0.0% |
| Nanbu | 0.3 | 0.1397 | 2.92 | 3975.17 |  | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.139 | 2.93 | 3994.94 |  | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.1392 | 2.93 | 3989.67 |  | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.1414 | 2.88 | 3926.26 |  | 0.0% |
| Nanbu, a step in 160 parts | 0.3 | 0.1556 | 2.62 | 3568.58 |  | 0.0% |
| Bird, a thread to a cell | 0.5 | 555.4 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.4121 | 1.00 | 1347.73 |  | 0.0% |
| Nanbu | 0.5 | 0.1396 | 2.95 | 3978.26 |  | 0.0% |
| H-DSMC, 2nd order | 0.5 | 0.1383 | 2.98 | 4016.16 |  | 0.0% |
| H-DSMC, 3rd order | 0.5 | 0.1385 | 2.98 | 4010.58 |  | 0.0% |
| Nanbu, a step in 16 parts | 0.5 | 0.1406 | 2.93 | 3949.40 |  | 0.0% |
| Nanbu, a step in 160 parts | 0.5 | 0.1504 | 2.74 | 3692.69 |  | 0.0% |

## B2: a beam (H100)

beam, Maxwell molecules: 1e+09 particles in 400000 cells of 2500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.591 | 1.00 | 1.00 | 1.01 | 0.0% |
| Bird, in batches | 0.3 | 0.5927 | 1.00 | 1.00 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.5097 | 1.16 | 1.16 | 2.06 | 0.2% |
| H-DSMC, 2nd order | 0.3 | 0.5158 | 1.15 | 1.15 | 1.94 | 0.1% |
| H-DSMC, 3rd order | 0.3 | 0.5152 | 1.15 | 1.15 | 1.91 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.5439 | 1.09 | 1.09 | 1.43 | 0.1% |

## B: many cells, collisions alone (H100)

one cell, Maxwell molecules: 1e+08 particles in 100 cells of 1000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.6852 | 0.03 | 1.00 |  | 0.0% |
| Bird, in batches | 0.3 | 0.019 | 1.00 | 36.07 |  | 0.6% |
| Nanbu | 0.3 | 0.007987 | 2.38 | 85.79 |  | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.009275 | 2.05 | 73.87 |  | 0.2% |
| H-DSMC, 3rd order | 0.3 | 0.009394 | 2.02 | 72.94 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.01435 | 1.32 | 47.74 |  | 0.1% |
| Nanbu, a step in 160 parts | 0.3 | 0.01717 | 1.11 | 39.91 |  | 0.1% |

## B2: a beam (H100)

beam, Maxwell molecules: 1e+09 particles in 400000 cells of 2500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.1 | 136.7 | 1.00 |  |  |  |
| Nanbu | 0.1 | 122.8 | 1.11 |  |  |  |
| H-DSMC, 2nd order | 0.1 | 123.2 | 1.11 |  |  |  |
| H-DSMC, 3rd order | 0.1 | 122.6 | 1.12 |  |  |  |
| Bird, in batches | 0.3 | 53.62 | 1.00 |  |  |  |
| Nanbu | 0.3 | 46.08 | 1.16 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 46.48 | 1.15 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 46.4 | 1.16 |  |  |  |

## B: many cells, collisions alone (H100)

one cell, Maxwell molecules: 1e+08 particles in 10000 cells of 10000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.01197 | 1.41 | 1.00 |  | 0.1% |
| Bird, in batches | 0.3 | 0.0169 | 1.00 | 0.71 |  | 0.3% |
| Nanbu | 0.3 | 0.007782 | 2.17 | 1.54 |  | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.008055 | 2.10 | 1.49 |  | 0.3% |
| H-DSMC, 3rd order | 0.3 | 0.008441 | 2.00 | 1.42 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.01211 | 1.40 | 0.99 |  | 0.0% |
| Nanbu, a step in 160 parts | 0.3 | 0.0159 | 1.06 | 0.75 |  | 0.3% |

## B2: a beam (H100)

beam, Maxwell molecules: 1e+09 particles in 400000 cells of 2500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.5 | 37.27 | 1.00 |  |  |  |
| Nanbu | 0.5 | 30.36 | 1.23 |  |  |  |
| H-DSMC, 2nd order | 0.5 | 30.54 | 1.22 |  |  |  |

## B: many cells, collisions alone (H100)

one cell, Maxwell molecules: 1e+08 particles in 1000000 cells of 100

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.01737 | 0.84 | 1.00 |  | 0.1% |
| Bird, in batches | 0.3 | 0.01457 | 1.00 | 1.19 |  | 0.0% |
| Nanbu | 0.3 | 0.006886 | 2.12 | 2.52 |  | 0.2% |
| H-DSMC, 2nd order | 0.3 | 0.00728 | 2.00 | 2.39 |  | 0.4% |
| H-DSMC, 3rd order | 0.3 | 0.007912 | 1.84 | 2.20 |  | 0.3% |
| Nanbu, a step in 16 parts | 0.3 | 0.01214 | 1.20 | 1.43 |  | 0.1% |
| Nanbu, a step in 160 parts | 0.3 | 0.01217 | 1.20 | 1.43 |  | 0.2% |

## C: one cell, by the cost of a collision (H100)

one cell, Maxwell molecules: 4e+05 particles in 1 cell of 400000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.5 | 0.1736 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.0006224 | 1.00 | 278.88 |  | 1.9% |
| Nanbu | 0.5 | 9.042e-05 | 6.88 | 1919.65 |  | 5.2% |
| H-DSMC, 2nd order | 0.5 | 0.0001152 | 5.40 | 1506.47 |  | 7.8% |
| H-DSMC, 3rd order | 0.5 | 0.0002231 | 2.79 | 778.15 |  | 18.2% |
| Nanbu, a step in 16 parts | 0.5 | 0.0007115 | 0.87 | 243.97 |  | 0.9% |
| Nanbu, a step in 160 parts | 0.5 | 0.007064 | 0.09 | 24.57 |  | 2.9% |

one cell, Maxwell molecules: 4e+05 particles in 1 cell of 400000, a collision of 100 turns

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.5 | 0.719 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.0006628 | 1.00 | 1084.93 |  | 2.0% |
| Nanbu | 0.5 | 0.0001404 | 4.72 | 5120.51 |  | 11.3% |
| H-DSMC, 2nd order | 0.5 | 0.0001318 | 5.03 | 5454.56 |  | 3.9% |
| H-DSMC, 3rd order | 0.5 | 0.000167 | 3.97 | 4305.03 |  | 3.5% |
| Nanbu, a step in 16 parts | 0.5 | 0.0007706 | 0.86 | 933.14 |  | 0.8% |
| Nanbu, a step in 160 parts | 0.5 | 0.007773 | 0.09 | 92.51 |  | 0.3% |

one cell, Maxwell molecules: 4e+05 particles in 1 cell of 400000, a collision of 10000 turns

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.5 | 36.21 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.0074 | 1.00 | 4893.32 |  | 0.3% |
| Nanbu | 0.5 | 0.001791 | 4.13 | 20215.06 |  | 0.4% |
| H-DSMC, 2nd order | 0.5 | 0.002404 | 3.08 | 15063.61 |  | 0.5% |
| H-DSMC, 3rd order | 0.5 | 0.002425 | 3.05 | 14932.40 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.5 | 0.009508 | 0.78 | 3808.38 |  | 0.1% |
| Nanbu, a step in 160 parts | 0.5 | 0.09422 | 0.08 | 384.32 |  | 0.0% |

one cell, Maxwell molecules: 4e+07 particles in 1 cell of 40000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.5 | 22.16 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.01542 | 1.00 | 1436.93 |  | 0.1% |
| Nanbu | 0.5 | 0.005095 | 3.03 | 4350.44 |  | 0.1% |
| H-DSMC, 2nd order | 0.5 | 0.005125 | 3.01 | 4325.02 |  | 0.1% |
| H-DSMC, 3rd order | 0.5 | 0.005197 | 2.97 | 4264.93 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.5 | 0.005762 | 2.68 | 3846.71 |  | 0.1% |
| Nanbu, a step in 160 parts | 0.5 | 0.008005 | 1.93 | 2768.63 |  | 0.8% |

one cell, Maxwell molecules: 4e+07 particles in 1 cell of 40000000, a collision of 100 turns

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.5 | 77.08 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.01782 | 1.00 | 4325.10 |  | 0.1% |
| Nanbu | 0.5 | 0.005984 | 2.98 | 12881.64 |  | 0.1% |
| H-DSMC, 2nd order | 0.5 | 0.006012 | 2.96 | 12821.60 |  | 0.1% |
| H-DSMC, 3rd order | 0.5 | 0.006048 | 2.95 | 12743.67 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.5 | 0.006617 | 2.69 | 11648.47 |  | 0.3% |
| Nanbu, a step in 160 parts | 0.5 | 0.007301 | 2.44 | 10556.60 |  | 0.6% |

one cell, Maxwell molecules: 4e+07 particles in 1 cell of 40000000, a collision of 10000 turns

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.5 | 3652 | 0.00 | 1.00 |  | 0.0% |
| Bird, in batches | 0.5 | 0.1886 | 1.00 | 19364.03 |  | 0.6% |
| Nanbu | 0.5 | 0.1691 | 1.12 | 21592.17 |  | 0.1% |
| H-DSMC, 2nd order | 0.5 | 0.1692 | 1.11 | 21590.86 |  | 0.0% |
| H-DSMC, 3rd order | 0.5 | 0.1697 | 1.11 | 21523.52 |  | 0.1% |
| Nanbu, a step in 16 parts | 0.5 | 0.174 | 1.08 | 20991.63 |  | 0.0% |
| Nanbu, a step in 160 parts | 0.5 | 0.1879 | 1.00 | 19440.17 |  | 0.0% |

## C1: past a cylinder (H100)

stream, variable hard spheres: 1.92e+07 particles in 86400 cells of 131

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 1.55 | 0.18 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 2 parts | 1.55 | 0.1447 | 1.24 |  | 2.08 |  |
| H-DSMC, 2nd order, a step in 3 parts | 1.55 | 0.1787 | 1.01 |  | 1.02 |  |
| H-DSMC, 3rd order, a step in 4 parts | 1.55 | 0.2372 | 0.76 |  | 0.56 |  |

## C3: past a cylinder, a denser stream (H100)

stream, variable hard spheres: 6.4e+07 particles in 432000 cells of 85

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 2 | 0.5259 | 1.00 |  | 1.00 |  |
| H-DSMC, 3rd order, a step in 5 parts | 2 | 0.5076 | 1.04 |  | 1.11 |  |
| Nanbu, a step in 3 parts | 2 | 0.4294 | 1.22 |  | 2.25 |  |

## C4: past a cylinder, a rarer stream (H100)

stream, variable hard spheres: 1.92e+07 particles in 28800 cells of 409

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 1.15 | 0.1926 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 2 parts | 1.15 | 0.1327 | 1.45 |  | 3.60 |  |
| H-DSMC, 3rd order, a step in 3 parts | 1.15 | 0.1679 | 1.15 |  | 1.37 |  |

## C5: past a cylinder, longer steps (H100)

stream, variable hard spheres: 1.92e+07 particles in 86400 cells of 131

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 3.1 | 0.1698 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 4 parts | 3.1 | 0.0932 | 1.82 |  | 3.20 |  |
| H-DSMC, 3rd order, a step in 8 parts | 3.1 | 0.1401 | 1.21 |  | 1.34 |  |
| Bird, in batches | 6.2 | 0.09211 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 8 parts | 6.2 | 0.06582 | 1.40 |  | 1.80 |  |
| H-DSMC, 3rd order, a step in 15 parts | 6.2 | 0.1541 | 0.60 |  | 0.50 |  |

## C6: past a cylinder, more particles (H100)

stream, variable hard spheres: 7.68e+07 particles in 86400 cells of 526

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 1.55 | 0.5819 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 2 parts | 1.55 | 0.4883 | 1.19 |  | 2.50 |  |
| H-DSMC, 2nd order, a step in 3 parts | 1.55 | 0.5124 | 1.14 |  | 1.81 |  |
| H-DSMC, 3rd order, a step in 4 parts | 1.55 | 0.5448 | 1.07 |  | 1.31 |  |
| Bird, in batches | 6.2 | 0.3032 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 8 parts | 6.2 | 0.185 | 1.64 |  | 2.95 |  |
| H-DSMC, 2nd order, a step in 12 parts | 6.2 | 0.2085 | 1.45 |  | 2.13 |  |
| H-DSMC, 3rd order, a step in 15 parts | 6.2 | 0.2369 | 1.28 |  | 1.59 |  |

stream, variable hard spheres: 3.07e+08 particles in 86400 cells of 2102

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 1.55 | 2.254 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 2 parts | 1.55 | 1.912 | 1.18 |  | 2.74 |  |
| H-DSMC, 2nd order, a step in 3 parts | 1.55 | 1.939 | 1.16 |  | 2.38 |  |
| H-DSMC, 3rd order, a step in 4 parts | 1.55 | 1.973 | 1.14 |  | 2.06 |  |
| Bird, in batches | 6.2 | 0.9801 | 1.00 |  | 1.00 |  |
| Nanbu, a step in 8 parts | 6.2 | 0.7045 | 1.39 |  | 2.42 |  |
| H-DSMC, 2nd order, a step in 12 parts | 6.2 | 0.7329 | 1.34 |  | 2.11 |  |
| H-DSMC, 3rd order, a step in 15 parts | 6.2 | 0.7649 | 1.28 |  | 1.85 |  |

## D2: two gases adrift, no flight (H100)

adrift, argon and helium: 1e+09 particles in 1000000 cells of 1000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.1913 | 0.92 | 1.00 | 0.92 | 0.1% |
| Bird, in batches | 0.3 | 0.1752 | 1.00 | 1.09 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.05596 | 3.13 | 3.42 | 3.13 | 1.2% |
| H-DSMC, 2nd order | 0.3 | 0.07372 | 2.38 | 2.60 | 2.38 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.07865 | 2.23 | 2.43 | 2.23 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.1389 | 1.26 | 1.38 | 1.26 | 0.0% |

adrift, argon and helium: 1e+09 particles in 10000 cells of 100000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2226 | 0.83 | 1.00 | 0.83 | 0.0% |
| Bird, in batches | 0.3 | 0.1851 | 1.00 | 1.20 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.06881 | 2.69 | 3.23 | 2.69 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.08386 | 2.21 | 2.65 | 2.21 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.0884 | 2.09 | 2.52 | 2.09 | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.1518 | 1.22 | 1.47 | 1.22 | 0.1% |

adrift, argon and helium: 1e+09 particles in 1000000 cells of 1000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.1 | 1.263 | 1.00 |  |  |  |
| Nanbu | 0.1 | 0.444 | 2.85 |  |  |  |
| H-DSMC, 2nd order | 0.1 | 0.4896 | 2.58 |  |  |  |
| H-DSMC, 3rd order | 0.1 | 0.5004 | 2.52 |  |  |  |
| Bird, in batches | 0.3 | 0.8811 | 1.00 |  |  |  |
| Nanbu | 0.3 | 0.2877 | 3.06 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 0.3753 | 2.35 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 0.4014 | 2.20 |  |  |  |
| Bird, in batches | 0.4 | 0.8675 | 1.00 |  |  |  |
| Nanbu | 0.4 | 0.2719 | 3.19 |  |  |  |
| H-DSMC, 2nd order | 0.4 | 0.3532 | 2.46 |  |  |  |
| H-DSMC, 3rd order | 0.4 | 0.3836 | 2.26 |  |  |  |

## D: one cell, to two mean collision times (H100)

one cell, Maxwell molecules: 1e+09 particles in 1 cell of 1000000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.5 | 0.412 | 1.00 |  |  |  |
| Nanbu | 0.000488 | 0.2345 | 1.76 |  |  |  |
| Nanbu | 0.00195 | 0.1698 | 2.43 |  |  |  |
| Nanbu | 0.00781 | 0.1482 | 2.78 |  |  |  |
| Nanbu | 0.0312 | 0.1418 | 2.91 |  |  |  |
| Nanbu | 0.0625 | 0.1407 | 2.93 |  |  |  |
| Nanbu | 0.125 | 0.14 | 2.94 |  |  |  |
| Nanbu | 0.25 | 0.1399 | 2.94 |  |  |  |
| Nanbu | 0.5 | 0.1398 | 2.95 |  |  |  |
| Nanbu | 1 | 0.1397 | 2.95 |  |  |  |
| H-DSMC, 2nd order | 0.0417 | 0.1418 | 2.90 |  |  |  |
| H-DSMC, 2nd order | 0.0833 | 0.1407 | 2.93 |  |  |  |
| H-DSMC, 2nd order | 0.167 | 0.1397 | 2.95 |  |  |  |
| H-DSMC, 2nd order | 0.333 | 0.1389 | 2.97 |  |  |  |
| H-DSMC, 2nd order | 0.667 | 0.1378 | 2.99 |  |  |  |
| H-DSMC, 3rd order | 0.0312 | 0.1428 | 2.89 |  |  |  |
| H-DSMC, 3rd order | 0.0625 | 0.1413 | 2.92 |  |  |  |
| H-DSMC, 3rd order | 0.125 | 0.1404 | 2.93 |  |  |  |
| H-DSMC, 3rd order | 0.25 | 0.1395 | 2.95 |  |  |  |
| H-DSMC, 3rd order | 0.5 | 0.1385 | 2.97 |  |  |  |
| H-DSMC, 4th order | 0.025 | 0.1436 | 2.87 |  |  |  |
| H-DSMC, 4th order | 0.05 | 0.1417 | 2.91 |  |  |  |
| H-DSMC, 4th order | 0.1 | 0.1406 | 2.93 |  |  |  |
| H-DSMC, 4th order | 0.2 | 0.1399 | 2.94 |  |  |  |
| H-DSMC, 4th order | 0.4 | 0.1389 | 2.97 |  |  |  |
| H-DSMC, 5th order | 0.0208 | 0.1446 | 2.85 |  |  |  |
| H-DSMC, 5th order | 0.0417 | 0.1422 | 2.90 |  |  |  |
| H-DSMC, 5th order | 0.0833 | 0.141 | 2.92 |  |  |  |
| H-DSMC, 5th order | 0.167 | 0.14 | 2.94 |  |  |  |
| H-DSMC, 5th order | 0.333 | 0.1392 | 2.96 |  |  |  |

## E: one cell, on the second card (B200)

one cell, Maxwell molecules: 1e+08 particles in 1 cell of 100000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.5 | 0.02139 | 1.00 |  |  | 0.1% |
| Nanbu | 0.5 | 0.009392 | 2.28 |  |  | 0.0% |
| H-DSMC, 2nd order | 0.5 | 0.009415 | 2.27 |  |  | 0.1% |
| H-DSMC, 3rd order | 0.5 | 0.009439 | 2.27 |  |  | 0.1% |
| Nanbu, a step in 16 parts | 0.5 | 0.009754 | 2.19 |  |  | 0.1% |
| Nanbu, a step in 160 parts | 0.5 | 0.01299 | 1.65 |  |  | 0.1% |

one cell, Maxwell molecules: 1e+09 particles in 1 cell of 1000000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.5 | 0.237 | 1.00 |  |  | 0.0% |
| Nanbu | 0.5 | 0.1003 | 2.36 |  |  | 0.0% |
| H-DSMC, 2nd order | 0.5 | 0.1003 | 2.36 |  |  | 0.0% |
| H-DSMC, 3rd order | 0.5 | 0.1003 | 2.36 |  |  | 0.0% |
| Nanbu, a step in 16 parts | 0.5 | 0.1006 | 2.35 |  |  | 0.0% |
| Nanbu, a step in 160 parts | 0.5 | 0.1041 | 2.28 |  |  | 0.0% |

one cell, Maxwell molecules: 4e+05 particles in 1 cell of 400000, a collision of 10000 turns

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.5 | 0.006217 | 1.00 |  |  | 0.8% |
| Nanbu | 0.5 | 0.001801 | 3.45 |  |  | 0.5% |
| H-DSMC, 2nd order | 0.5 | 0.002419 | 2.57 |  |  | 0.2% |
| H-DSMC, 3rd order | 0.5 | 0.002432 | 2.56 |  |  | 0.3% |
| Nanbu, a step in 16 parts | 0.5 | 0.009619 | 0.65 |  |  | 0.1% |
| Nanbu, a step in 160 parts | 0.5 | 0.09561 | 0.07 |  |  | 0.0% |

## F1: a whole flow, by its size (H100)

shear, Maxwell molecules: 1e+09 particles in 20000000 cells of 50

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2803 | 1.37 | 1.00 | 2.01 | 0.0% |
| Bird, in batches | 0.3 | 0.3831 | 1.00 | 0.73 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2677 | 1.43 | 1.05 | 2.30 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2703 | 1.42 | 1.04 | 2.23 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2747 | 1.39 | 1.02 | 2.13 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.3404 | 1.13 | 0.82 | 1.26 | 0.0% |

shear, Maxwell molecules: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.3405 | 0.96 | 1.00 | 0.92 | 0.0% |
| Bird, in batches | 0.3 | 0.3264 | 1.00 | 1.04 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2426 | 1.35 | 1.40 | 2.20 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2479 | 1.32 | 1.37 | 2.04 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2509 | 1.30 | 1.36 | 1.96 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2801 | 1.17 | 1.22 | 1.43 | 0.0% |

shear, Maxwell molecules: 1e+09 particles in 200000 cells of 5000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.3441 | 0.97 | 1.00 | 0.94 | 0.0% |
| Bird, in batches | 0.3 | 0.3343 | 1.00 | 1.03 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2534 | 1.32 | 1.36 | 2.02 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2545 | 1.31 | 1.35 | 1.98 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2575 | 1.30 | 1.34 | 1.91 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2843 | 1.18 | 1.21 | 1.45 | 0.0% |

shear, Maxwell molecules: 1e+09 particles in 20000 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2862 | 1.19 | 1.00 | 1.51 | 0.0% |
| Bird, in batches | 0.3 | 0.3418 | 1.00 | 0.84 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2484 | 1.38 | 1.15 | 2.31 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2588 | 1.32 | 1.11 | 2.01 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2598 | 1.32 | 1.10 | 1.98 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2829 | 1.21 | 1.01 | 1.55 | 0.0% |

shear, Maxwell molecules: 1e+09 particles in 2000 cells of 500000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 1.159 | 0.31 | 1.00 | 0.18 | 0.0% |
| Bird, in batches | 0.3 | 0.356 | 1.00 | 3.26 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2588 | 1.38 | 4.48 | 2.31 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.2706 | 1.32 | 4.28 | 1.98 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2705 | 1.32 | 4.29 | 1.98 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.313 | 1.14 | 3.70 | 1.33 | 0.0% |

shear, Maxwell molecules: 1e+09 particles in 200 cells of 5000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 4.852 | 0.09 | 1.00 | 0.05 | 0.0% |
| Bird, in batches | 0.3 | 0.4234 | 1.00 | 11.46 | 1.00 | 0.3% |
| Nanbu | 0.3 | 0.2829 | 1.50 | 17.15 | 2.38 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2869 | 1.48 | 16.91 | 2.29 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2878 | 1.47 | 16.86 | 2.27 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.305 | 1.39 | 15.91 | 1.95 | 0.0% |

shear, Maxwell molecules: 1e+08 particles in 2000000 cells of 50

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.02861 | 1.37 | 1.00 | 2.00 | 0.1% |
| Bird, in batches | 0.3 | 0.03928 | 1.00 | 0.73 | 1.00 | 0.2% |
| Nanbu | 0.3 | 0.02691 | 1.46 | 1.06 | 2.38 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.02726 | 1.44 | 1.05 | 2.28 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.02788 | 1.41 | 1.03 | 2.14 | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.03437 | 1.14 | 0.83 | 1.30 | 0.0% |

shear, Maxwell molecules: 1e+08 particles in 200000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.0336 | 0.99 | 1.00 | 0.99 | 0.1% |
| Bird, in batches | 0.3 | 0.03343 | 1.00 | 1.01 | 1.00 | 0.3% |
| Nanbu | 0.3 | 0.02453 | 1.36 | 1.37 | 2.25 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.02536 | 1.32 | 1.33 | 2.01 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.02584 | 1.29 | 1.30 | 1.89 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.02866 | 1.17 | 1.17 | 1.42 | 0.1% |

shear, Maxwell molecules: 1e+08 particles in 20000 cells of 5000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.02935 | 1.18 | 1.00 | 1.43 | 0.0% |
| Bird, in batches | 0.3 | 0.0345 | 1.00 | 0.85 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.02563 | 1.35 | 1.15 | 2.09 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.02592 | 1.33 | 1.13 | 2.01 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.0264 | 1.31 | 1.11 | 1.91 | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.03144 | 1.10 | 0.93 | 1.22 | 0.0% |

shear, Maxwell molecules: 1e+08 particles in 2000 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.07547 | 0.47 | 1.00 | 0.30 | 0.0% |
| Bird, in batches | 0.3 | 0.03535 | 1.00 | 2.14 | 1.00 | 0.2% |
| Nanbu | 0.3 | 0.02519 | 1.40 | 3.00 | 2.38 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.02638 | 1.34 | 2.86 | 2.05 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.0267 | 1.32 | 2.83 | 1.97 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.03329 | 1.06 | 2.27 | 1.13 | 0.0% |

shear, Maxwell molecules: 1e+08 particles in 200 cells of 500000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.4876 | 0.08 | 1.00 | 0.04 | 0.0% |
| Bird, in batches | 0.3 | 0.03683 | 1.00 | 13.24 | 1.00 | 0.3% |
| Nanbu | 0.3 | 0.0263 | 1.40 | 18.54 | 2.38 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.02758 | 1.34 | 17.68 | 2.01 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.02778 | 1.33 | 17.55 | 1.98 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.03461 | 1.06 | 14.09 | 1.14 | 0.2% |

## F2: a whole flow, by the size of a cell (H100)

shear, Maxwell molecules: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 0.6488 | 0.39 | 0.43 | 0.85 | 0.0% |
| Bird, a thread to a cell | 0.5 | 0.2797 | 0.91 | 1.00 | 0.85 | 0.0% |
| Bird, in batches | 0.1 | 0.7088 | 0.36 | 0.39 | 0.62 | 0.1% |
| Bird, in batches | 0.5 | 0.2541 | 1.00 | 1.10 | 1.00 | 0.1% |
| Nanbu | 0.1 | 0.5644 | 0.45 | 0.50 | 1.72 | 0.0% |
| Nanbu | 0.5 | 0.1814 | 1.40 | 1.54 | 2.08 | 0.1% |
| H-DSMC, 2nd order | 0.1 | 0.571 | 0.44 | 0.49 | 1.59 | 0.0% |
| H-DSMC, 2nd order | 0.5 | 0.1819 | 1.40 | 1.54 | 2.03 | 0.0% |
| H-DSMC, 3rd order | 0.1 | 0.5719 | 0.44 | 0.49 | 1.58 | 0.1% |
| H-DSMC, 3rd order | 0.4 | 0.2103 | 1.21 | 1.33 | 1.86 | 0.0% |
| Nanbu, a step in 16 parts | 0.1 | 0.5952 | 0.43 | 0.47 | 1.25 | 0.0% |
| Nanbu, a step in 16 parts | 0.5 | 0.2182 | 1.16 | 1.28 | 1.34 | 0.0% |

shear, Maxwell molecules: 1e+09 particles in 2000 cells of 500000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 1.466 | 0.20 | 0.74 | 0.18 | 0.0% |
| Bird, a thread to a cell | 0.5 | 1.088 | 0.27 | 1.00 | 0.18 | 0.0% |
| Bird, in batches | 0.1 | 0.7418 | 0.40 | 1.47 | 0.70 | 0.3% |
| Bird, in batches | 0.5 | 0.2933 | 1.00 | 3.71 | 1.00 | 0.2% |
| Nanbu | 0.1 | 0.6029 | 0.49 | 1.81 | 1.65 | 0.1% |
| Nanbu | 0.5 | 0.1974 | 1.49 | 5.51 | 2.33 | 0.0% |
| H-DSMC, 2nd order | 0.1 | 0.6111 | 0.48 | 1.78 | 1.53 | 0.0% |
| H-DSMC, 2nd order | 0.5 | 0.1968 | 1.49 | 5.53 | 2.28 | 0.0% |
| H-DSMC, 3rd order | 0.1 | 0.6119 | 0.48 | 1.78 | 1.52 | 0.1% |
| H-DSMC, 3rd order | 0.4 | 0.23 | 1.28 | 4.73 | 1.98 | 0.0% |
| Nanbu, a step in 16 parts | 0.1 | 0.6413 | 0.46 | 1.70 | 1.21 | 0.2% |
| Nanbu, a step in 16 parts | 0.5 | 0.2454 | 1.20 | 4.44 | 1.39 | 0.1% |

## F3: a whole flow, small (H100)

shear, Maxwell molecules: 1e+07 particles in 20000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.00321 | 1.25 | 1.00 | 1.59 | 0.1% |
| Bird, in batches | 0.3 | 0.004004 | 1.00 | 0.80 | 1.00 | 0.3% |
| Nanbu | 0.3 | 0.002819 | 1.42 | 1.14 | 2.23 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.003089 | 1.30 | 1.04 | 1.75 | 0.2% |
| H-DSMC, 3rd order | 0.3 | 0.003318 | 1.21 | 0.97 | 1.47 | 0.4% |
| Nanbu, a step in 16 parts | 0.3 | 0.004033 | 0.99 | 0.80 | 0.98 | 0.0% |

shear, Maxwell molecules: 1e+07 particles in 200 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.04921 | 0.08 | 1.00 | 0.05 | 0.1% |
| Bird, in batches | 0.3 | 0.004171 | 1.00 | 11.80 | 1.00 | 0.2% |
| Nanbu | 0.3 | 0.002868 | 1.45 | 17.16 | 2.34 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.003111 | 1.34 | 15.82 | 1.87 | 0.2% |
| H-DSMC, 3rd order | 0.3 | 0.003264 | 1.28 | 15.08 | 1.66 | 0.2% |
| Nanbu, a step in 16 parts | 0.3 | 0.005234 | 0.80 | 9.40 | 0.68 | 0.2% |

## F4: a wall set in motion, to its end (H100)

wall, Maxwell molecules: 1e+09 particles in 1999900 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 64.97 | 1.09 | 1.00 |  |  |
| Bird, in batches | 0.1 | 70.96 | 1.00 | 0.92 |  |  |
| Nanbu | 0.1 | 56.74 | 1.25 | 1.14 |  |  |
| H-DSMC, 2nd order | 0.1 | 57.24 | 1.24 | 1.14 |  |  |
| H-DSMC, 3rd order | 0.1 | 57.45 | 1.24 | 1.13 |  |  |
| Nanbu, a step in 16 parts | 0.1 | 59.53 | 1.19 | 1.09 |  |  |
| Bird, a thread to a cell | 0.3 | 33.86 | 0.96 | 1.00 |  |  |
| Bird, in batches | 0.3 | 32.35 | 1.00 | 1.05 |  |  |
| Nanbu | 0.3 | 24.14 | 1.34 | 1.40 |  |  |
| H-DSMC, 2nd order | 0.3 | 24.57 | 1.32 | 1.38 |  |  |
| H-DSMC, 3rd order | 0.3 | 24.96 | 1.30 | 1.36 |  |  |
| Nanbu, a step in 16 parts | 0.3 | 27.82 | 1.16 | 1.22 |  |  |
| Bird, a thread to a cell | 0.5 | 27.95 | 0.91 | 1.00 |  |  |
| Bird, in batches | 0.5 | 25.41 | 1.00 | 1.10 |  |  |
| Nanbu | 0.5 | 18.14 | 1.40 | 1.54 |  |  |
| H-DSMC, 2nd order | 0.5 | 18.16 | 1.40 | 1.54 |  |  |
| H-DSMC, 3rd order | 0.4 | 21.09 | 1.20 | 1.33 |  |  |
| Nanbu, a step in 16 parts | 0.5 | 21.78 | 1.17 | 1.28 |  |  |

wall, Maxwell molecules: 1e+09 particles in 350 cells of 2857142

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.1 | 75.57 | 1.00 |  |  |  |
| Nanbu | 0.1 | 60.65 | 1.25 |  |  |  |
| H-DSMC, 2nd order | 0.1 | 61.13 | 1.24 |  |  |  |
| H-DSMC, 3rd order | 0.1 | 61.16 | 1.24 |  |  |  |
| Nanbu, a step in 16 parts | 0.1 | 64.25 | 1.18 |  |  |  |
| Bird, in batches | 0.3 | 40.09 | 1.00 |  |  |  |
| Nanbu | 0.3 | 26.75 | 1.50 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 27.49 | 1.46 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 27.64 | 1.45 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 30.38 | 1.32 |  |  |  |
| Bird, in batches | 0.5 | 32.2 | 1.00 |  |  |  |
| Nanbu | 0.5 | 20.59 | 1.56 |  |  |  |
| H-DSMC, 2nd order | 0.5 | 20.76 | 1.55 |  |  |  |
| H-DSMC, 3rd order | 0.4 | 23.84 | 1.35 |  |  |  |
| Nanbu, a step in 16 parts | 0.5 | 24.01 | 1.34 |  |  |  |

wall, Maxwell molecules: 9.99e+07 particles in 199850 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.1 | 6.571 | 1.11 | 1.00 |  |  |
| Bird, in batches | 0.1 | 7.263 | 1.00 | 0.90 |  |  |
| Nanbu | 0.1 | 5.791 | 1.25 | 1.13 |  |  |
| H-DSMC, 2nd order | 0.1 | 5.928 | 1.23 | 1.11 |  |  |
| H-DSMC, 3rd order | 0.1 | 5.969 | 1.22 | 1.10 |  |  |
| Nanbu, a step in 16 parts | 0.1 | 6.073 | 1.20 | 1.08 |  |  |
| Bird, a thread to a cell | 0.3 | 3.352 | 1.00 | 1.00 |  |  |
| Bird, in batches | 0.3 | 3.345 | 1.00 | 1.00 |  |  |
| Nanbu | 0.3 | 2.442 | 1.37 | 1.37 |  |  |
| H-DSMC, 2nd order | 0.3 | 2.527 | 1.32 | 1.33 |  |  |
| H-DSMC, 3rd order | 0.3 | 2.569 | 1.30 | 1.30 |  |  |
| Nanbu, a step in 16 parts | 0.3 | 2.852 | 1.17 | 1.18 |  |  |
| Bird, a thread to a cell | 0.5 | 2.741 | 0.99 | 1.00 |  |  |
| Bird, in batches | 0.5 | 2.717 | 1.00 | 1.01 |  |  |
| Nanbu | 0.5 | 1.816 | 1.50 | 1.51 |  |  |
| H-DSMC, 2nd order | 0.5 | 1.847 | 1.47 | 1.48 |  |  |
| H-DSMC, 3rd order | 0.4 | 2.16 | 1.26 | 1.27 |  |  |
| Nanbu, a step in 16 parts | 0.5 | 2.248 | 1.21 | 1.22 |  |  |

wall, Maxwell molecules: 1e+08 particles in 350 cells of 285714

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.1 | 7.698 | 1.00 |  |  |  |
| Nanbu | 0.1 | 6.013 | 1.28 |  |  |  |
| H-DSMC, 2nd order | 0.1 | 6.12 | 1.26 |  |  |  |
| H-DSMC, 3rd order | 0.1 | 6.159 | 1.25 |  |  |  |
| Nanbu, a step in 16 parts | 0.1 | 7.207 | 1.07 |  |  |  |
| Bird, in batches | 0.3 | 3.605 | 1.00 |  |  |  |
| Nanbu | 0.3 | 2.583 | 1.40 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 2.662 | 1.35 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 2.717 | 1.33 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 3.31 | 1.09 |  |  |  |
| Bird, in batches | 0.5 | 3.077 | 1.00 |  |  |  |
| Nanbu | 0.5 | 2.006 | 1.53 |  |  |  |
| H-DSMC, 2nd order | 0.5 | 2.01 | 1.53 |  |  |  |
| H-DSMC, 3rd order | 0.4 | 2.343 | 1.31 |  |  |  |
| Nanbu, a step in 16 parts | 0.5 | 2.571 | 1.20 |  |  |  |

## F5: a shear wave, to its end (H100)

wave, Maxwell molecules: 1e+08 particles in 500 cells of 200000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.1 | 11.48 | 1.00 |  |  |  |
| Nanbu | 0.1 | 9.089 | 1.26 |  |  |  |
| H-DSMC, 2nd order | 0.1 | 9.275 | 1.24 |  |  |  |
| H-DSMC, 3rd order | 0.1 | 9.332 | 1.23 |  |  |  |
| Nanbu, a step in 16 parts | 0.1 | 10.82 | 1.06 |  |  |  |
| Bird, in batches | 0.2 | 6.665 | 1.00 |  |  |  |
| Nanbu | 0.2 | 5.035 | 1.32 |  |  |  |
| H-DSMC, 2nd order | 0.2 | 5.252 | 1.27 |  |  |  |
| H-DSMC, 3rd order | 0.2 | 5.269 | 1.26 |  |  |  |
| Nanbu, a step in 16 parts | 0.2 | 6.45 | 1.03 |  |  |  |
| Bird, in batches | 0.3 | 5.304 | 1.00 |  |  |  |
| Nanbu | 0.3 | 3.775 | 1.41 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 3.975 | 1.33 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 4.001 | 1.33 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 4.994 | 1.06 |  |  |  |
| Bird, in batches | 0.4 | 4.783 | 1.00 |  |  |  |
| Nanbu | 0.4 | 3.202 | 1.49 |  |  |  |
| H-DSMC, 2nd order | 0.4 | 3.278 | 1.46 |  |  |  |
| H-DSMC, 3rd order | 0.4 | 3.416 | 1.40 |  |  |  |
| Nanbu, a step in 16 parts | 0.4 | 4.257 | 1.12 |  |  |  |

## F6: a whole flow, a costly made-up collision (H100)

shear, Maxwell molecules: 7e+05 particles in 1400 cells of 500, a collision of 10000 turns

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.09215 | 0.11 | 1.00 | 0.11 | 0.1% |
| Bird, in batches | 0.3 | 0.01007 | 1.00 | 9.15 | 1.00 | 1.3% |
| Nanbu | 0.3 | 0.00442 | 2.28 | 20.85 | 2.36 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.004624 | 2.18 | 19.93 | 2.25 | 0.2% |
| H-DSMC, 3rd order | 0.3 | 0.005739 | 1.75 | 16.06 | 1.79 | 0.2% |
| Nanbu, a step in 16 parts | 0.3 | 0.0185 | 0.54 | 4.98 | 0.53 | 0.0% |

shear, Maxwell molecules: 7e+07 particles in 140000 cells of 500, a collision of 10000 turns

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.4436 | 0.74 | 1.00 | 0.73 | 0.0% |
| Bird, in batches | 0.3 | 0.3262 | 1.00 | 1.36 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.3135 | 1.04 | 1.42 | 1.04 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.3147 | 1.04 | 1.41 | 1.04 | 0.1% |
| H-DSMC, 3rd order | 0.3 | 0.3157 | 1.03 | 1.41 | 1.03 | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.3246 | 1.00 | 1.37 | 1.01 | 0.1% |

## F7: a whole flow, on the second card (B200)

shear, Maxwell molecules: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.147 | 1.18 | 1.00 | 1.50 | 0.0% |
| Bird, in batches | 0.3 | 0.1738 | 1.00 | 0.85 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.1507 | 1.15 | 0.98 | 1.39 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.1535 | 1.13 | 0.96 | 1.34 | 0.1% |
| H-DSMC, 3rd order | 0.3 | 0.1544 | 1.13 | 0.95 | 1.32 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.1671 | 1.04 | 0.88 | 1.09 | 0.0% |

shear, Maxwell molecules: 1e+09 particles in 200 cells of 5000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 4.54 | 0.04 | 1.00 | 0.02 | 0.0% |
| Bird, in batches | 0.3 | 0.1898 | 1.00 | 23.91 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.1385 | 1.37 | 32.77 | 2.26 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.1414 | 1.34 | 32.11 | 2.17 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.1425 | 1.33 | 31.86 | 2.11 | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.1546 | 1.23 | 29.37 | 1.65 | 0.0% |

shear, Maxwell molecules: 2e+09 particles in 4000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2932 | 1.18 | 1.00 | 1.50 | 0.0% |
| Bird, in batches | 0.3 | 0.3466 | 1.00 | 0.85 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.302 | 1.15 | 0.97 | 1.38 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.3075 | 1.13 | 0.95 | 1.32 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.3091 | 1.12 | 0.95 | 1.31 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.3333 | 1.04 | 0.88 | 1.09 | 0.0% |

## G: gases (H100)

shear, hard spheres: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.248 | 1.25 | 1.00 | 1.98 | 0.0% |
| Bird, in batches | 0.3 | 0.3098 | 1.00 | 0.80 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2492 | 1.24 | 1.00 | 1.95 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2514 | 1.23 | 0.99 | 1.87 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2527 | 1.23 | 0.98 | 1.84 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2662 | 1.16 | 0.93 | 1.54 | 0.0% |

shear, hard spheres: 1e+09 particles in 20000 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2569 | 1.22 | 1.00 | 1.84 | 0.0% |
| Bird, in batches | 0.3 | 0.3138 | 1.00 | 0.82 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.2233 | 1.41 | 1.15 | 3.65 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2285 | 1.37 | 1.12 | 3.18 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2295 | 1.37 | 1.12 | 3.05 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2497 | 1.26 | 1.03 | 2.06 | 0.1% |

shear, hard spheres: 1e+09 particles in 200 cells of 5000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 4.813 | 0.08 | 1.00 | 0.04 | 0.2% |
| Bird, in batches | 0.3 | 0.3706 | 1.00 | 12.99 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2403 | 1.54 | 20.03 | 3.74 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2422 | 1.53 | 19.87 | 3.61 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2427 | 1.53 | 19.83 | 3.55 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2531 | 1.46 | 19.02 | 2.94 | 0.1% |

shear, variable hard spheres: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2764 | 1.15 | 1.00 | 1.46 | 0.0% |
| Bird, in batches | 0.3 | 0.3188 | 1.00 | 0.87 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2518 | 1.27 | 1.10 | 1.99 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2552 | 1.25 | 1.08 | 1.90 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.256 | 1.25 | 1.08 | 1.87 | 0.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.2776 | 1.15 | 1.00 | 1.44 | 0.1% |

shear, variable hard spheres: 1e+09 particles in 20000 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2735 | 1.22 | 1.00 | 1.72 | 0.6% |
| Bird, in batches | 0.3 | 0.334 | 1.00 | 0.82 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.2303 | 1.45 | 1.19 | 3.56 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2409 | 1.39 | 1.14 | 2.81 | 0.2% |
| H-DSMC, 3rd order | 0.3 | 0.2419 | 1.38 | 1.13 | 2.76 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2679 | 1.25 | 1.02 | 1.84 | 0.0% |

shear, variable soft spheres: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2837 | 1.14 | 1.00 | 1.40 | 0.0% |
| Bird, in batches | 0.3 | 0.3229 | 1.00 | 0.88 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.2588 | 1.25 | 1.10 | 1.86 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.262 | 1.23 | 1.08 | 1.79 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2627 | 1.23 | 1.08 | 1.77 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2842 | 1.14 | 1.00 | 1.39 | 0.1% |

shear, variable soft spheres: 1e+09 particles in 20000 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2894 | 1.17 | 1.00 | 1.49 | 0.0% |
| Bird, in batches | 0.3 | 0.3387 | 1.00 | 0.85 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.2348 | 1.44 | 1.23 | 3.31 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2447 | 1.38 | 1.18 | 2.70 | 0.1% |
| H-DSMC, 3rd order | 0.3 | 0.2465 | 1.37 | 1.17 | 2.62 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2734 | 1.24 | 1.06 | 1.78 | 0.0% |

wave, hard spheres: 1e+08 particles in 500 cells of 200000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 26.29 | 1.00 |  |  |  |
| Nanbu | 0.3 | 18 | 1.46 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 18.54 | 1.42 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 19.04 | 1.38 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 21.68 | 1.21 |  |  |  |

wave, variable hard spheres: 1e+08 particles in 500 cells of 200000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 11.4 | 1.00 |  |  |  |
| Nanbu | 0.3 | 7.774 | 1.47 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 8.2 | 1.39 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 8.38 | 1.36 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 9.821 | 1.16 |  |  |  |

wave, variable soft spheres: 1e+08 particles in 500 cells of 200000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 10.47 | 1.00 |  |  |  |
| Nanbu | 0.3 | 7.024 | 1.49 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 7.383 | 1.42 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 7.592 | 1.38 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 8.994 | 1.16 |  |  |  |

wave, soft Maxwell molecules: 1e+08 particles in 500 cells of 200000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 5.699 | 1.00 |  |  |  |
| Nanbu | 0.3 | 4.031 | 1.41 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 4.267 | 1.34 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 4.376 | 1.30 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 5.386 | 1.06 |  |  |  |

wave, hard spheres: 1e+08 particles in 500 cells of 200000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.5 | 20.47 | 1.00 |  |  |  |
| Nanbu | 0.5 | 11.83 | 1.73 |  |  |  |
| H-DSMC, 2nd order | 0.5 | 12.02 | 1.70 |  |  |  |
| Nanbu, a step in 16 parts | 0.5 | 14.76 | 1.39 |  |  |  |

## H: a heated gas (H100)

heat, Maxwell molecules: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.3452 | 1.00 | 1.00 | 1.01 | 0.2% |
| Bird, in batches | 0.3 | 0.3462 | 1.00 | 1.00 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.2612 | 1.33 | 1.32 | 2.21 | 0.5% |
| H-DSMC, 2nd order | 0.3 | 0.2649 | 1.31 | 1.30 | 2.09 | 0.2% |
| H-DSMC, 3rd order | 0.3 | 0.2687 | 1.29 | 1.28 | 1.99 | 0.2% |
| Nanbu, a step in 16 parts | 0.3 | 0.2993 | 1.16 | 1.15 | 1.43 | 0.2% |
| Bird, in batches | 0.3 | 207.8 | 1.00 |  |  |  |
| Nanbu | 0.3 | 157.4 | 1.32 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 159.2 | 1.31 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 161.6 | 1.29 |  |  |  |

heat, hard spheres: 1e+08 particles in 200000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 152.7 | 1.00 |  |  |  |
| Nanbu | 0.3 | 120 | 1.27 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 122 | 1.25 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 124.8 | 1.22 |  |  |  |

## M: two gases left to mix (H100)

mix, argon and helium: 1e+09 particles in 1250000 cells of 800

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.5771 | 1.01 | 1.00 | 1.04 | 0.0% |
| Bird, in batches | 0.3 | 0.5834 | 1.00 | 0.99 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.4949 | 1.18 | 1.17 | 2.43 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.4968 | 1.17 | 1.16 | 2.31 | 0.1% |
| H-DSMC, 3rd order | 0.3 | 0.5024 | 1.16 | 1.15 | 2.16 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.5474 | 1.07 | 1.05 | 1.31 | 0.0% |

mix, argon and helium: 1e+08 particles in 125000 cells of 800

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 340.1 | 1.00 |  |  |  |
| Nanbu | 0.3 | 283.5 | 1.20 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 289 | 1.18 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 294.7 | 1.15 |  |  |  |
| Bird, in batches | 0.5 | 239.7 | 1.00 |  |  |  |
| Nanbu | 0.5 | 182.7 | 1.31 |  |  |  |
| H-DSMC, 2nd order | 0.5 | 183.9 | 1.30 |  |  |  |

## P1: argon, by the size of the gas (H100)

shear, atoms followed along their path: 1e+05 particles in 200 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.3918 | 0.19 | 1.00 | 0.17 | 0.6% |
| Bird, in batches | 0.3 | 0.0758 | 1.00 | 5.17 | 1.00 | 3.3% |
| Nanbu | 0.3 | 0.03439 | 2.20 | 11.39 | 2.63 | 2.2% |
| H-DSMC, 2nd order | 0.3 | 0.05011 | 1.51 | 7.82 | 1.65 | 1.0% |
| H-DSMC, 3rd order | 0.3 | 0.06364 | 1.19 | 6.16 | 1.20 | 3.6% |
| Nanbu, a step in 16 parts | 0.3 | 0.2205 | 0.34 | 1.78 | 0.31 | 2.3% |

shear, atoms followed along their path: 1e+06 particles in 2000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.4128 | 0.23 | 1.00 | 0.22 | 1.0% |
| Bird, in batches | 0.3 | 0.09592 | 1.00 | 4.30 | 1.00 | 0.8% |
| Nanbu | 0.3 | 0.04076 | 2.35 | 10.13 | 2.74 | 2.0% |
| H-DSMC, 2nd order | 0.3 | 0.06071 | 1.58 | 6.80 | 1.70 | 1.8% |
| H-DSMC, 3rd order | 0.3 | 0.07187 | 1.33 | 5.74 | 1.37 | 4.3% |
| Nanbu, a step in 16 parts | 0.3 | 0.2708 | 0.35 | 1.52 | 0.33 | 0.7% |

shear, atoms followed along their path: 1e+07 particles in 20000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.4647 | 0.77 | 1.00 | 0.75 | 0.2% |
| Bird, in batches | 0.3 | 0.3595 | 1.00 | 1.29 | 1.00 | 0.7% |
| Nanbu | 0.3 | 0.1282 | 2.80 | 3.62 | 3.77 | 1.9% |
| H-DSMC, 2nd order | 0.3 | 0.1744 | 2.06 | 2.66 | 2.45 | 29.6% |
| H-DSMC, 3rd order | 0.3 | 0.192 | 1.87 | 2.42 | 2.13 | 2.5% |
| Nanbu, a step in 16 parts | 0.3 | 0.4868 | 0.74 | 0.95 | 0.71 | 1.2% |

shear, atoms followed along their path: 1e+08 particles in 200000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 1.718 | 0.75 | 1.00 | 0.67 | 0.1% |
| Bird, in batches | 0.3 | 1.284 | 1.00 | 1.34 | 1.00 | 0.2% |
| Nanbu | 0.3 | 0.9911 | 1.30 | 1.73 | 1.51 | 0.2% |
| H-DSMC, 2nd order | 0.3 | 1.027 | 1.25 | 1.67 | 1.42 | 0.1% |
| H-DSMC, 3rd order | 0.3 | 1.058 | 1.21 | 1.62 | 1.35 | 1.4% |
| Nanbu, a step in 16 parts | 0.3 | 1.481 | 0.87 | 1.16 | 0.82 | 0.4% |

shear, atoms followed along their path by way: 1e+05 particles in 200 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 1.443 | 0.12 | 1.00 | 0.11 | 0.2% |
| Bird, in batches | 0.3 | 0.1679 | 1.00 | 8.59 | 1.00 | 1.4% |
| Nanbu | 0.3 | 0.06139 | 2.73 | 23.50 | 3.12 | 3.1% |
| H-DSMC, 2nd order | 0.3 | 0.1003 | 1.67 | 14.39 | 1.76 | 3.8% |
| H-DSMC, 3rd order | 0.3 | 0.1307 | 1.28 | 11.04 | 1.31 | 0.7% |
| Nanbu, a step in 16 parts | 0.3 | 0.515 | 0.33 | 2.80 | 0.31 | 1.0% |

shear, atoms followed along their path by way: 1e+06 particles in 2000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 1.506 | 0.17 | 1.00 | 0.17 | 0.2% |
| Bird, in batches | 0.3 | 0.256 | 1.00 | 5.88 | 1.00 | 0.6% |
| Nanbu | 0.3 | 0.07959 | 3.22 | 18.92 | 3.51 | 1.5% |
| H-DSMC, 2nd order | 0.3 | 0.1386 | 1.85 | 10.87 | 1.91 | 1.6% |
| H-DSMC, 3rd order | 0.3 | 0.1718 | 1.49 | 8.76 | 1.51 | 1.6% |
| Nanbu, a step in 16 parts | 0.3 | 0.677 | 0.38 | 2.22 | 0.37 | 1.5% |

shear, atoms followed along their path by way: 1e+07 particles in 20000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 1.573 | 0.40 | 1.00 | 0.38 | 0.1% |
| Bird, in batches | 0.3 | 0.6304 | 1.00 | 2.50 | 1.00 | 0.3% |
| Nanbu | 0.3 | 0.2432 | 2.59 | 6.47 | 2.96 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.3203 | 1.97 | 4.91 | 2.13 | 3.6% |
| H-DSMC, 3rd order | 0.3 | 0.3596 | 1.75 | 4.38 | 1.86 | 9.7% |
| Nanbu, a step in 16 parts | 0.3 | 1.134 | 0.56 | 1.39 | 0.54 | 0.4% |

shear, atoms followed along their path by way: 1e+08 particles in 200000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 5.25 | 0.45 | 1.00 | 0.41 | 0.1% |
| Bird, in batches | 0.3 | 2.379 | 1.00 | 2.21 | 1.00 | 0.3% |
| Nanbu | 0.3 | 1.927 | 1.23 | 2.72 | 1.30 | 1.6% |
| H-DSMC, 2nd order | 0.3 | 1.989 | 1.20 | 2.64 | 1.25 | 0.9% |
| H-DSMC, 3rd order | 0.3 | 2.044 | 1.16 | 2.57 | 1.21 | 0.3% |
| Nanbu, a step in 16 parts | 0.3 | 2.788 | 0.85 | 1.88 | 0.83 | 0.1% |

## P2: argon, by the size of a cell (H100)

shear, atoms followed along their path: 1e+07 particles in 200000 cells of 50

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2343 | 1.47 | 1.00 | 1.58 | 0.4% |
| Bird, in batches | 0.3 | 0.3447 | 1.00 | 0.68 | 1.00 | 0.2% |
| Nanbu | 0.3 | 0.1884 | 1.83 | 1.24 | 2.08 | 0.6% |
| H-DSMC, 2nd order | 0.3 | 0.1809 | 1.91 | 1.29 | 2.21 | 1.2% |
| H-DSMC, 3rd order | 0.3 | 0.1896 | 1.82 | 1.24 | 2.05 | 1.8% |
| Nanbu, a step in 16 parts | 0.3 | 0.3307 | 1.04 | 0.71 | 1.05 | 0.2% |

shear, atoms followed along their path: 1e+07 particles in 2000 cells of 5000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 0.3561 | 1.00 |  | 1.00 | 1.4% |
| Nanbu | 0.3 | 0.1429 | 2.49 |  | 3.23 | 1.3% |
| H-DSMC, 2nd order | 0.3 | 0.1865 | 1.91 |  | 2.23 | 2.7% |
| H-DSMC, 3rd order | 0.3 | 0.2173 | 1.64 |  | 1.81 | 15.8% |
| Nanbu, a step in 16 parts | 0.3 | 0.4618 | 0.77 |  | 0.74 | 0.8% |

shear, atoms followed along their path: 1e+07 particles in 200 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 0.3143 | 1.00 |  | 1.00 | 0.6% |
| Nanbu | 0.3 | 0.1884 | 1.67 |  | 1.91 | 0.7% |
| H-DSMC, 2nd order | 0.3 | 0.2025 | 1.55 |  | 1.71 | 0.4% |
| H-DSMC, 3rd order | 0.3 | 0.2292 | 1.37 |  | 1.47 | 1.4% |
| Nanbu, a step in 16 parts | 0.3 | 0.4858 | 0.65 |  | 0.61 | 1.7% |

shear, atoms followed along their path: 1e+06 particles in 20000 cells of 50

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.07883 | 1.18 | 1.00 | 1.21 | 0.9% |
| Bird, in batches | 0.3 | 0.09326 | 1.00 | 0.85 | 1.00 | 2.7% |
| Nanbu | 0.3 | 0.04129 | 2.26 | 1.91 | 2.59 | 3.8% |
| H-DSMC, 2nd order | 0.3 | 0.05976 | 1.56 | 1.32 | 1.67 | 2.1% |
| H-DSMC, 3rd order | 0.3 | 0.0746 | 1.25 | 1.06 | 1.27 | 3.6% |
| Nanbu, a step in 16 parts | 0.3 | 0.09583 | 0.97 | 0.82 | 0.96 | 1.5% |

shear, atoms followed along their path: 1e+06 particles in 200 cells of 5000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 0.1006 | 1.00 |  | 1.00 | 1.9% |
| Nanbu | 0.3 | 0.03876 | 2.60 |  | 2.90 | 2.7% |
| H-DSMC, 2nd order | 0.3 | 0.05614 | 1.79 |  | 1.89 | 2.0% |
| H-DSMC, 3rd order | 0.3 | 0.07194 | 1.40 |  | 1.43 | 1.2% |
| Nanbu, a step in 16 parts | 0.3 | 0.2803 | 0.36 |  | 0.34 | 1.6% |

shear, atoms followed along their path by way: 1e+07 particles in 200000 cells of 50

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.7018 | 0.73 | 1.00 | 0.71 | 0.5% |
| Bird, in batches | 0.3 | 0.5131 | 1.00 | 1.37 | 1.00 | 1.0% |
| Nanbu | 0.3 | 0.258 | 1.99 | 2.72 | 2.21 | 1.1% |
| H-DSMC, 2nd order | 0.3 | 0.3055 | 1.68 | 2.30 | 1.79 | 1.1% |
| H-DSMC, 3rd order | 0.3 | 0.3858 | 1.33 | 1.82 | 1.38 | 0.8% |
| Nanbu, a step in 16 parts | 0.3 | 1.028 | 0.50 | 0.68 | 0.48 | 0.2% |

shear, atoms followed along their path by way: 1e+07 particles in 2000 cells of 5000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 0.6416 | 1.00 |  | 1.00 | 1.5% |
| Nanbu | 0.3 | 0.2477 | 2.59 |  | 2.95 | 0.6% |
| H-DSMC, 2nd order | 0.3 | 0.3197 | 2.01 |  | 2.18 | 1.9% |
| H-DSMC, 3rd order | 0.3 | 0.3571 | 1.80 |  | 1.91 | 7.9% |
| Nanbu, a step in 16 parts | 0.3 | 1.129 | 0.57 |  | 0.55 | 0.7% |

shear, atoms followed along their path by way: 1e+07 particles in 200 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 0.6562 | 1.00 |  | 1.00 | 2.8% |
| Nanbu | 0.3 | 0.2494 | 2.63 |  | 3.01 | 22.7% |
| H-DSMC, 2nd order | 0.3 | 0.3192 | 2.06 |  | 2.24 | 0.8% |
| H-DSMC, 3rd order | 0.3 | 0.3766 | 1.74 |  | 1.85 | 1.1% |
| Nanbu, a step in 16 parts | 0.3 | 1.113 | 0.59 |  | 0.57 | 1.4% |

shear, atoms followed along their path by way: 1e+06 particles in 20000 cells of 50

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.2442 | 1.00 | 1.00 | 0.99 | 1.0% |
| Bird, in batches | 0.3 | 0.2431 | 1.00 | 1.00 | 1.00 | 2.1% |
| Nanbu | 0.3 | 0.0902 | 2.69 | 2.71 | 2.82 | 1.9% |
| H-DSMC, 2nd order | 0.3 | 0.1286 | 1.89 | 1.90 | 1.93 | 1.5% |
| H-DSMC, 3rd order | 0.3 | 0.1759 | 1.38 | 1.39 | 1.40 | 1.1% |
| Nanbu, a step in 16 parts | 0.3 | 0.3095 | 0.79 | 0.79 | 0.78 | 0.6% |

shear, atoms followed along their path by way: 1e+06 particles in 200 cells of 5000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 0.253 | 1.00 |  | 1.00 | 2.5% |
| Nanbu | 0.3 | 0.08075 | 3.13 |  | 3.40 | 1.6% |
| H-DSMC, 2nd order | 0.3 | 0.1352 | 1.87 |  | 1.95 | 3.4% |
| H-DSMC, 3rd order | 0.3 | 0.1778 | 1.42 |  | 1.44 | 1.4% |
| Nanbu, a step in 16 parts | 0.3 | 0.682 | 0.37 |  | 0.36 | 0.2% |

## P3: argon, by the length of a step (H100)

shear, atoms followed along their path: 1e+06 particles in 2000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.6 | 0.07739 | 0.80 |  | 0.83 | 3.3% |
| Bird, in batches | 1.2 | 0.07074 | 0.87 |  | 0.89 | 0.1% |
| Bird, in batches | 2.4 | 0.07149 | 0.86 |  | 0.87 | 1.1% |
| Bird, in batches | 4.8 | 0.0616 | 1.00 |  | 1.00 | 0.7% |
| Bird, in batches | 9.6 | 0.06401 | 0.96 |  | 0.96 | 0.1% |
| Nanbu | 0.5 | 0.02827 | 2.18 |  | 2.56 | 1.2% |
| H-DSMC, 2nd order | 0.5 | 0.04093 | 1.50 |  | 1.71 | 0.8% |
| H-DSMC, 3rd order | 0.4 | 0.05864 | 1.05 |  | 1.15 | 0.9% |

shear, atoms followed along their path: 1e+07 particles in 20000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.6 | 0.2179 | 0.77 |  | 0.85 | 1.0% |
| Bird, in batches | 1.2 | 0.2254 | 0.74 |  | 0.77 | 0.9% |
| Bird, in batches | 2.4 | 0.1872 | 0.90 |  | 0.91 | 1.4% |
| Bird, in batches | 4.8 | 0.1677 | 1.00 |  | 1.00 | 0.4% |
| Bird, in batches | 9.6 | 0.2403 | 0.70 |  | 0.69 | 0.4% |
| Nanbu | 0.5 | 0.1041 | 1.61 |  | 2.17 | 0.5% |
| H-DSMC, 2nd order | 0.5 | 0.1184 | 1.42 |  | 1.81 | 0.6% |
| H-DSMC, 3rd order | 0.4 | 0.1776 | 0.94 |  | 1.16 | 0.7% |

shear, atoms followed along their path: 1e+07 particles in 200 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.6 | 0.2931 | 0.61 |  | 0.63 | 3.2% |
| Bird, in batches | 1.2 | 0.1803 | 1.00 |  | 1.00 | 5.1% |
| Bird, in batches | 2.4 | 0.2029 | 0.89 |  | 0.86 | 0.4% |
| Bird, in batches | 4.8 | 0.2018 | 0.89 |  | 0.85 | 1.3% |
| Bird, in batches | 9.6 | 0.2492 | 0.72 |  | 0.68 | 0.4% |
| Nanbu | 0.5 | 0.1566 | 1.15 |  | 1.32 | 0.3% |
| H-DSMC, 2nd order | 0.5 | 0.1214 | 1.49 |  | 1.82 | 1.1% |
| H-DSMC, 3rd order | 0.4 | 0.1512 | 1.19 |  | 1.45 | 0.5% |

shear, atoms followed along their path by way: 1e+06 particles in 2000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.6 | 0.2274 | 0.50 |  | 0.51 | 0.9% |
| Bird, in batches | 1.2 | 0.1621 | 0.70 |  | 0.71 | 0.6% |
| Bird, in batches | 2.4 | 0.1344 | 0.85 |  | 0.85 | 3.0% |
| Bird, in batches | 4.8 | 0.1139 | 1.00 |  | 1.00 | 0.1% |
| Bird, in batches | 9.6 | 0.1137 | 1.00 |  | 1.00 | 0.1% |
| Nanbu | 0.5 | 0.04956 | 2.29 |  | 2.52 | 1.7% |
| H-DSMC, 2nd order | 0.5 | 0.08899 | 1.28 |  | 1.36 | 2.0% |
| H-DSMC, 3rd order | 0.4 | 0.145 | 0.78 |  | 0.82 | 13.5% |

shear, atoms followed along their path by way: 1e+07 particles in 20000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.6 | 0.4835 | 0.63 |  | 0.65 | 1.5% |
| Bird, in batches | 1.2 | 0.377 | 0.80 |  | 0.81 | 0.6% |
| Bird, in batches | 2.4 | 0.3024 | 1.00 |  | 1.00 | 0.7% |
| Bird, in batches | 4.8 | 0.3253 | 0.93 |  | 0.92 | 1.8% |
| Bird, in batches | 9.6 | 0.3675 | 0.82 |  | 0.81 | 0.1% |
| Nanbu | 0.5 | 0.2046 | 1.48 |  | 1.68 | 0.2% |
| H-DSMC, 2nd order | 0.5 | 0.4944 | 0.61 |  | 0.64 | 0.2% |
| H-DSMC, 3rd order | 0.4 | 0.3196 | 0.95 |  | 1.04 | 1.7% |

shear, atoms followed along their path by way: 1e+07 particles in 200 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.6 | 0.4269 | 0.75 |  | 0.78 | 0.9% |
| Bird, in batches | 1.2 | 0.3901 | 0.82 |  | 0.83 | 0.8% |
| Bird, in batches | 2.4 | 0.3394 | 0.94 |  | 0.95 | 0.8% |
| Bird, in batches | 4.8 | 0.3185 | 1.00 |  | 1.00 | 0.3% |
| Bird, in batches | 9.6 | 0.3924 | 0.81 |  | 0.81 | 0.1% |
| Nanbu | 0.5 | 0.2035 | 1.57 |  | 1.80 | 0.1% |
| H-DSMC, 2nd order | 0.5 | 0.2276 | 1.40 |  | 1.58 | 0.3% |
| H-DSMC, 3rd order | 0.4 | 0.3173 | 1.00 |  | 1.12 | 1.4% |

## P4: argon, paths in finer strides (H100)

shear, atoms followed along their path: 1e+06 particles in 2000 cells of 500, strides of 0.0025

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 1.54 | 0.21 | 1.00 | 0.20 | 0.5% |
| Bird, in batches | 0.3 | 0.3204 | 1.00 | 4.81 | 1.00 | 1.6% |
| Nanbu | 0.3 | 0.1198 | 2.68 | 12.86 | 2.84 | 4.4% |
| H-DSMC, 2nd order | 0.3 | 0.1722 | 1.86 | 8.94 | 1.91 | 1.0% |
| H-DSMC, 3rd order | 0.3 | 0.2281 | 1.40 | 6.75 | 1.41 | 1.7% |
| Nanbu, a step in 16 parts | 0.3 | 0.9004 | 0.36 | 1.71 | 0.35 | 1.5% |

shear, atoms followed along their path: 1e+07 particles in 20000 cells of 500, strides of 0.0025

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 1.641 | 0.40 | 1.00 | 0.38 | 0.1% |
| Bird, in batches | 0.3 | 0.658 | 1.00 | 2.49 | 1.00 | 1.5% |
| Nanbu | 0.3 | 0.3057 | 2.15 | 5.37 | 2.39 | 13.6% |
| H-DSMC, 2nd order | 0.3 | 0.3923 | 1.68 | 4.18 | 1.77 | 2.5% |
| H-DSMC, 3rd order | 0.3 | 0.4933 | 1.33 | 3.33 | 1.37 | 3.6% |
| Nanbu, a step in 16 parts | 0.3 | 1.549 | 0.42 | 1.06 | 0.41 | 0.3% |

shear, atoms followed along their path: 1e+07 particles in 200 cells of 50000, strides of 0.0025

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 0.7698 | 1.00 |  | 1.00 | 0.4% |
| Nanbu | 0.3 | 0.2896 | 2.66 |  | 2.97 | 1.3% |
| H-DSMC, 2nd order | 0.3 | 0.3986 | 1.93 |  | 2.06 | 2.2% |
| H-DSMC, 3rd order | 0.3 | 0.4532 | 1.70 |  | 1.77 | 1.1% |
| Nanbu, a step in 16 parts | 0.3 | 1.537 | 0.50 |  | 0.49 | 0.5% |

shear, atoms followed along their path by way: 1e+06 particles in 2000 cells of 500, strides of 0.0025

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 5.795 | 0.15 | 1.00 | 0.15 | 0.2% |
| Bird, in batches | 0.3 | 0.8947 | 1.00 | 6.48 | 1.00 | 1.3% |
| Nanbu | 0.3 | 0.2451 | 3.65 | 23.64 | 3.76 | 0.9% |
| H-DSMC, 2nd order | 0.3 | 0.4614 | 1.94 | 12.56 | 1.95 | 1.7% |
| H-DSMC, 3rd order | 0.3 | 0.585 | 1.53 | 9.91 | 1.53 | 1.0% |
| Nanbu, a step in 16 parts | 0.3 | 2.499 | 0.36 | 2.32 | 0.36 | 0.6% |

shear, atoms followed along their path by way: 1e+07 particles in 20000 cells of 500, strides of 0.0025

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 5.988 | 0.28 | 1.00 | 0.27 | 0.4% |
| Bird, in batches | 0.3 | 1.665 | 1.00 | 3.60 | 1.00 | 0.8% |
| Nanbu | 0.3 | 0.736 | 2.26 | 8.14 | 2.34 | 0.4% |
| H-DSMC, 2nd order | 0.3 | 0.929 | 1.79 | 6.45 | 1.84 | 0.4% |
| H-DSMC, 3rd order | 0.3 | 1.112 | 1.50 | 5.38 | 1.52 | 1.6% |
| Nanbu, a step in 16 parts | 0.3 | 3.741 | 0.44 | 1.60 | 0.44 | 0.3% |

shear, atoms followed along their path by way: 1e+07 particles in 200 cells of 50000, strides of 0.0025

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 1.705 | 1.00 |  | 1.00 | 2.0% |
| Nanbu | 0.3 | 0.7385 | 2.31 |  | 2.40 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.946 | 1.80 |  | 1.85 | 0.6% |
| H-DSMC, 3rd order | 0.3 | 1.132 | 1.51 |  | 1.53 | 0.4% |
| Nanbu, a step in 16 parts | 0.3 | 3.53 | 0.48 |  | 0.48 | 0.6% |

## P5: argon, a shear wave to its end (H100)

wave, atoms followed along their path: 5e+07 particles in 500 cells of 100000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 160.8 | 1.00 |  |  |  |
| Nanbu | 0.3 | 103.3 | 1.56 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 109.3 | 1.47 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 115.2 | 1.40 |  |  |  |
| Nanbu, a step in 16 parts | 0.3 | 195.4 | 0.82 |  |  |  |

wave, atoms followed along their path by way: 5e+07 particles in 500 cells of 100000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 293.8 | 1.00 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 229.7 | 1.28 |  |  |  |

wave, atoms followed along their path: 5e+07 particles in 500 cells of 100000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 1.2 | 110.8 | 1.00 |  |  |  |
| Bird, in batches | 2.4 | 116.8 | 0.95 |  |  |  |
| Bird, in batches | 4.8 | 149.4 | 0.74 |  |  |  |
| Bird, in batches | 9.6 | 232.6 | 0.48 |  |  |  |
| Nanbu | 0.5 | 82.53 | 1.34 |  |  |  |
| H-DSMC, 2nd order | 0.5 | 85.86 | 1.29 |  |  |  |
| H-DSMC, 3rd order | 0.4 | 99.09 | 1.12 |  |  |  |

## P6: argon, a step in parts and rounds that do not wait (H100)

shear, atoms followed along their path: 1e+06 particles in 2000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 2.4 | 0.4824 | 0.17 ± 0.01 | 1.00 ± 0.00 | 0.17 | 0.3% |
| Bird, in batches | 1.2 | 0.09069 | 0.91 ± 0.04 | 5.34 ± 0.15 | 0.92 | 2.3% |
| Bird, in batches | 2.4 | 0.08631 | 0.95 ± 0.03 | 5.64 ± 0.27 | 0.95 | 1.4% |
| Bird, in batches | 4.8 | 0.08392 | 0.99 ± 0.01 | 5.90 ± 0.48 | 0.98 | 0.6% |
| Nanbu, a step in 3 parts, no round waits | 2.4 | 0.01949 | 4.23 ± 0.13 | 24.95 ± 1.11 | 4.46 | 0.9% |
| Nanbu, a step in 3 parts, its rounds wait | 2.4 | 0.02231 | 3.69 ± 0.08 | 21.88 ± 1.20 | 3.86 | 1.0% |
| H-DSMC, 2nd order, a step in 5 parts, no round waits | 2.4 | 0.03555 | 2.33 ± 0.02 | 13.85 ± 1.02 | 2.38 | 0.8% |
| H-DSMC, 2nd order, a step in 5 parts, its rounds wait | 2.4 | 0.04553 | 1.81 ± 0.11 | 10.60 ± 0.11 | 1.83 | 1.0% |
| H-DSMC, 3rd order, a step in 6 parts, no round waits | 2.4 | 0.05011 | 1.66 ± 0.02 | 9.89 ± 0.83 | 1.67 | 0.8% |
| H-DSMC, 3rd order, a step in 6 parts, its rounds wait | 2.4 | 0.06797 | 1.21 ± 0.08 | 7.10 ± 0.08 | 1.22 | 0.6% |

shear, atoms followed along their path: 1e+07 particles in 20000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 2.4 | 0.4958 | 0.39 ± 0.01 | 1.00 ± 0.00 | 0.38 | 0.2% |
| Bird, in batches | 1.2 | 0.2213 | 0.87 ± 0.01 | 2.26 ± 0.12 | 0.90 | 3.2% |
| Bird, in batches | 2.4 | 0.1931 | 1.00 ± 0.00 | 2.58 ± 0.09 | 1.00 | 1.3% |
| Bird, in batches | 4.8 | 0.1971 | 0.97 ± 0.01 | 2.52 ± 0.06 | 0.96 | 0.6% |
| Nanbu, no round waits | 0.5 | 0.1146 | 1.68 ± 0.04 | 4.33 ± 0.06 | 2.16 | 0.6% |
| Nanbu, its rounds wait | 0.5 | 0.1159 | 1.66 ± 0.03 | 4.28 ± 0.06 | 2.13 | 2.4% |
| H-DSMC, 2nd order, no round waits | 0.5 | 0.1355 | 1.42 ± 0.02 | 3.66 ± 0.07 | 1.74 | 0.9% |
| H-DSMC, 2nd order, its rounds wait | 0.5 | 0.1371 | 1.40 ± 0.03 | 3.62 ± 0.06 | 1.71 | 2.5% |
| H-DSMC, 3rd order, no round waits | 0.4 | 0.1711 | 1.12 ± 0.01 | 2.90 ± 0.07 | 1.37 | 0.8% |
| H-DSMC, 3rd order, its rounds wait | 0.4 | 0.1881 | 1.02 ± 0.01 | 2.65 ± 0.08 | 1.22 | 2.6% |
| Nanbu, a step in 3 parts, no round waits | 2.4 | 0.08206 | 2.34 ± 0.05 | 6.05 ± 0.08 | 2.45 | 0.3% |
| Nanbu, a step in 3 parts, its rounds wait | 2.4 | 0.08303 | 2.31 ± 0.06 | 5.98 ± 0.09 | 2.42 | 0.4% |
| Nanbu, a step in 6 parts, no round waits | 2.4 | 0.08929 | 2.15 ± 0.04 | 5.56 ± 0.09 | 2.24 | 0.4% |
| Nanbu, a step in 6 parts, its rounds wait | 2.4 | 0.09724 | 1.98 ± 0.04 | 5.10 ± 0.08 | 2.04 | 1.2% |
| H-DSMC, 2nd order, a step in 5 parts, no round waits | 2.4 | 0.09784 | 1.96 ± 0.03 | 5.08 ± 0.11 | 2.03 | 0.5% |
| H-DSMC, 2nd order, a step in 5 parts, its rounds wait | 2.4 | 0.1155 | 1.66 ± 0.03 | 4.30 ± 0.08 | 1.70 | 2.1% |
| H-DSMC, 2nd order, a step in 6 parts, no round waits | 2.4 | 0.1012 | 1.90 ± 0.03 | 4.91 ± 0.11 | 1.96 | 0.4% |
| H-DSMC, 2nd order, a step in 6 parts, its rounds wait | 2.4 | 0.1251 | 1.54 ± 0.03 | 3.97 ± 0.08 | 1.57 | 0.8% |
| H-DSMC, 3rd order, a step in 6 parts, no round waits | 2.4 | 0.1109 | 1.73 ± 0.01 | 4.48 ± 0.12 | 1.78 | 0.3% |
| H-DSMC, 3rd order, a step in 6 parts, its rounds wait | 2.4 | 0.156 | 1.23 ± 0.01 | 3.19 ± 0.09 | 1.25 | 1.6% |

shear, atoms followed along their path: 1e+08 particles in 200000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 2.4 | 1.525 | 0.66 ± 0.01 | 1.00 ± 0.00 | 0.61 | 0.1% |
| Bird, in batches | 1.2 | 1.001 | 1.00 ± 0.00 | 1.52 ± 0.02 | 1.00 | 0.5% |
| Bird, in batches | 2.4 | 1.026 | 0.98 ± 0.01 | 1.49 ± 0.01 | 0.92 | 0.4% |
| Bird, in batches | 4.8 | 1.275 | 0.79 ± 0.01 | 1.20 ± 0.00 | 0.72 | 0.1% |
| Nanbu, a step in 3 parts, no round waits | 2.4 | 0.6859 | 1.46 ± 0.01 | 2.22 ± 0.01 | 1.41 | 0.1% |
| Nanbu, a step in 3 parts, its rounds wait | 2.4 | 0.7078 | 1.41 ± 0.02 | 2.16 ± 0.03 | 1.37 | 0.1% |
| H-DSMC, 2nd order, a step in 5 parts, no round waits | 2.4 | 0.7167 | 1.40 ± 0.01 | 2.13 ± 0.02 | 1.35 | 0.1% |
| H-DSMC, 2nd order, a step in 5 parts, its rounds wait | 2.4 | 0.7503 | 1.34 ± 0.02 | 2.03 ± 0.03 | 1.28 | 0.2% |
| H-DSMC, 3rd order, a step in 6 parts, no round waits | 2.4 | 0.7239 | 1.38 ± 0.01 | 2.11 ± 0.02 | 1.33 | 0.1% |
| H-DSMC, 3rd order, a step in 6 parts, its rounds wait | 2.4 | 0.7891 | 1.27 ± 0.01 | 1.93 ± 0.03 | 1.22 | 0.1% |

shear, atoms followed along their path: 1e+07 particles in 200000 cells of 50

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 2.4 | 0.1968 | 0.97 ± 0.03 | 1.00 ± 0.00 | 0.98 | 0.5% |
| Bird, in batches | 1.2 | 0.2186 | 0.87 ± 0.02 | 0.91 ± 0.05 | 0.90 | 1.5% |
| Bird, in batches | 2.4 | 0.1929 | 0.99 ± 0.01 | 1.03 ± 0.04 | 0.99 | 2.5% |
| Bird, in batches | 4.8 | 0.1928 | 0.99 ± 0.01 | 1.02 ± 0.03 | 0.98 | 1.1% |
| Nanbu, a step in 3 parts, no round waits | 2.4 | 0.08683 | 2.19 ± 0.06 | 2.27 ± 0.02 | 2.29 | 0.3% |
| Nanbu, a step in 3 parts, its rounds wait | 2.4 | 0.08909 | 2.13 ± 0.06 | 2.21 ± 0.03 | 2.23 | 2.4% |
| H-DSMC, 2nd order, a step in 5 parts, no round waits | 2.4 | 0.1034 | 1.84 ± 0.03 | 1.91 ± 0.03 | 1.90 | 0.5% |
| H-DSMC, 2nd order, a step in 5 parts, its rounds wait | 2.4 | 0.1221 | 1.56 ± 0.04 | 1.61 ± 0.02 | 1.60 | 2.6% |
| H-DSMC, 3rd order, a step in 6 parts, no round waits | 2.4 | 0.1152 | 1.65 ± 0.02 | 1.71 ± 0.04 | 1.70 | 0.3% |
| H-DSMC, 3rd order, a step in 6 parts, its rounds wait | 2.4 | 0.1714 | 1.12 ± 0.06 | 1.16 ± 0.06 | 1.13 | 1.2% |

shear, atoms followed along their path: 1e+07 particles in 200 cells of 50000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 1.2 | 0.2298 | 0.88 ± 0.01 |  | 0.90 | 1.7% |
| Bird, in batches | 2.4 | 0.202 | 1.00 ± 0.00 |  | 1.00 | 0.8% |
| Bird, in batches | 4.8 | 0.2094 | 0.96 ± 0.02 |  | 0.95 | 6.3% |
| Nanbu, a step in 3 parts, no round waits | 2.4 | 0.07661 | 2.63 ± 0.07 |  | 2.76 | 0.7% |
| Nanbu, a step in 3 parts, its rounds wait | 2.4 | 0.07631 | 2.64 ± 0.07 |  | 2.78 | 2.6% |
| H-DSMC, 2nd order, a step in 5 parts, no round waits | 2.4 | 0.09273 | 2.17 ± 0.04 |  | 2.25 | 0.7% |
| H-DSMC, 2nd order, a step in 5 parts, its rounds wait | 2.4 | 0.1227 | 1.70 ± 0.13 |  | 1.74 | 1.8% |
| H-DSMC, 3rd order, a step in 6 parts, no round waits | 2.4 | 0.1034 | 1.95 ± 0.02 |  | 2.00 | 0.3% |
| H-DSMC, 3rd order, a step in 6 parts, its rounds wait | 2.4 | 0.1509 | 1.34 ± 0.01 |  | 1.35 | 0.6% |

## P7: argon, a shear wave to its end, a step in parts (H100)

wave, atoms followed along their path: 5e+07 particles in 500 cells of 100000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 1.2 | 132.7 | 1.00 |  |  |  |
| Bird, in batches | 2.4 | 133.8 | 0.99 |  |  |  |
| H-DSMC, 2nd order | 0.5 | 95.94 | 1.38 |  |  |  |
| H-DSMC, 3rd order | 0.4 | 111.1 | 1.19 |  |  |  |
| Nanbu, a step in 3 parts | 2.4 | 67.06 | 1.98 |  |  |  |
| Nanbu, a step in 6 parts | 2.4 | 70.14 | 1.89 |  |  |  |
| H-DSMC, 2nd order, a step in 5 parts | 2.4 | 74.38 | 1.78 |  |  |  |
| H-DSMC, 2nd order, a step in 6 parts | 2.4 | 75.75 | 1.75 |  |  |  |
| H-DSMC, 3rd order, a step in 6 parts | 2.4 | 76.78 | 1.73 |  |  |  |

## P8: argon by its own force, a step in parts (H100)

shear, argon by its own force: 1e+06 particles in 2000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 2.4 | 0.5224 | 0.17 ± 0.01 | 1.00 ± 0.00 | 0.17 | 0.2% |
| Bird, in batches | 1.2 | 0.09509 | 0.92 ± 0.02 | 5.51 ± 0.19 | 0.94 | 1.9% |
| Bird, in batches | 2.4 | 0.09114 | 0.96 ± 0.03 | 5.75 ± 0.21 | 0.97 | 1.6% |
| Bird, in batches | 4.8 | 0.08804 | 1.00 ± 0.00 | 6.00 ± 0.39 | 0.99 | 0.4% |
| Nanbu, a step in 3 parts | 2.4 | 0.02578 | 3.40 ± 0.13 | 20.30 ± 0.47 | 3.56 | 1.5% |
| H-DSMC, 2nd order, a step in 5 parts | 2.4 | 0.04015 | 2.18 ± 0.01 | 13.14 ± 0.79 | 2.24 | 0.8% |
| H-DSMC, 3rd order, a step in 6 parts | 2.4 | 0.05851 | 1.50 ± 0.01 | 9.05 ± 0.65 | 1.52 | 0.7% |

shear, argon by its own force: 1e+07 particles in 20000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 2.4 | 0.5374 | 0.45 ± 0.01 | 1.00 ± 0.00 | 0.44 | 0.2% |
| Bird, in batches | 1.2 | 0.2706 | 0.89 ± 0.01 | 1.99 ± 0.08 | 0.91 | 1.3% |
| Bird, in batches | 2.4 | 0.2414 | 1.00 ± 0.00 | 2.23 ± 0.07 | 1.00 | 1.1% |
| Bird, in batches | 4.8 | 0.2425 | 0.99 ± 0.01 | 2.22 ± 0.04 | 0.98 | 0.5% |
| Nanbu, a step in 3 parts | 2.4 | 0.1262 | 1.90 ± 0.04 | 4.26 ± 0.02 | 1.95 | 1.6% |
| H-DSMC, 2nd order, a step in 5 parts | 2.4 | 0.146 | 1.64 ± 0.03 | 3.68 ± 0.04 | 1.67 | 0.2% |
| H-DSMC, 3rd order, a step in 6 parts | 2.4 | 0.1625 | 1.48 ± 0.01 | 3.31 ± 0.06 | 1.50 | 0.2% |

shear, argon by its own force: 1e+08 particles in 200000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 2.4 | 1.939 | 0.75 ± 0.01 | 1.00 ± 0.00 | 0.72 | 0.1% |
| Bird, in batches | 1.2 | 1.456 | 1.00 ± 0.00 | 1.33 ± 0.01 | 1.00 | 0.2% |
| Bird, in batches | 2.4 | 1.483 | 0.98 ± 0.00 | 1.31 ± 0.01 | 0.95 | 0.2% |
| Bird, in batches | 4.8 | 1.716 | 0.85 ± 0.00 | 1.13 ± 0.00 | 0.80 | 0.1% |
| Nanbu, a step in 3 parts | 2.4 | 1.116 | 1.30 ± 0.01 | 1.74 ± 0.00 | 1.27 | 0.0% |
| H-DSMC, 2nd order, a step in 5 parts | 2.4 | 1.151 | 1.26 ± 0.01 | 1.68 ± 0.00 | 1.23 | 0.1% |
| H-DSMC, 3rd order, a step in 6 parts | 2.4 | 1.167 | 1.25 ± 0.01 | 1.66 ± 0.01 | 1.21 | 0.1% |

## R: vortices (B200)

vortices, variable hard spheres: 1e+09 particles in 23803200 cells of 42

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.1948 | 1.60 | 1.00 | 5.07 | 0.1% |
| Bird, in batches | 0.3 | 0.3116 | 1.00 | 0.63 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2651 | 1.18 | 0.73 | 1.47 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2676 | 1.16 | 0.73 | 1.43 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.269 | 1.16 | 0.72 | 1.42 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.3299 | 0.94 | 0.59 | 0.89 | 0.0% |

vortices, variable hard spheres: 1e+09 particles in 14400 cells of 69444

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.285 | 0.86 | 1.00 | 0.65 | 0.4% |
| Bird, in batches | 0.3 | 0.2439 | 1.00 | 1.17 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.21 | 1.16 | 1.36 | 1.80 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2106 | 1.16 | 1.35 | 1.77 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2115 | 1.15 | 1.35 | 1.74 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.2183 | 1.12 | 1.31 | 1.51 | 0.0% |

## R: vortices (H100)

vortices, variable hard spheres: 1.21e+07 particles in 288000 cells of 42

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 182.2 |  | 1.00 |  |  |
| Nanbu | 0.3 | 196.7 |  | 0.93 |  |  |
| H-DSMC, 2nd order | 0.3 | 201.8 |  | 0.90 |  |  |
| H-DSMC, 3rd order | 0.3 | 211 |  | 0.86 |  |  |
| Bird, a thread to a cell | 0.3 | 185.6 |  | 1.00 |  |  |
| Nanbu | 0.3 | 201.7 |  | 0.92 |  |  |
| H-DSMC, 2nd order | 0.3 | 206.2 |  | 0.90 |  |  |
| H-DSMC, 3rd order | 0.3 | 217.5 |  | 0.85 |  |  |
| Bird, a thread to a cell | 0.3 | 187.6 |  | 1.00 |  |  |
| Nanbu | 0.3 | 203.6 |  | 0.92 |  |  |
| H-DSMC, 2nd order | 0.3 | 211.5 |  | 0.89 |  |  |
| H-DSMC, 3rd order | 0.3 | 221.7 |  | 0.85 |  |  |
| Bird, a thread to a cell | 0.3 | 190 |  | 1.00 |  |  |
| Nanbu | 0.3 | 204.4 |  | 0.93 |  |  |
| H-DSMC, 2nd order | 0.3 | 215.2 |  | 0.88 |  |  |
| H-DSMC, 3rd order | 0.3 | 226.2 |  | 0.84 |  |  |

## S: a mixture spun up (H100)

spin, argon and helium: 1e+09 particles in 500000 cells of 2000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.6112 | 1.02 | 1.00 | 1.10 | 0.0% |
| Bird, in batches | 0.3 | 0.6229 | 1.00 | 0.98 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.5432 | 1.15 | 1.13 | 2.51 | 0.1% |
| H-DSMC, 2nd order | 0.3 | 0.5499 | 1.13 | 1.11 | 2.28 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.5516 | 1.13 | 1.11 | 2.20 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.5934 | 1.05 | 1.03 | 1.29 | 0.0% |
| Bird, in batches | 0.3 | 760 | 1.00 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 673.8 | 1.13 |  |  |  |

spin, argon and helium: 1e+08 particles in 50000 cells of 2000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 77.27 | 1.00 |  |  |  |
| Nanbu | 0.3 | 67.35 | 1.15 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 67.91 | 1.14 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 69.09 | 1.12 |  |  |  |

## T: between two cylinders (H100)

torque, variable hard spheres: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 0.3085 | 1.17 | 1.00 | 1.58 | 0.1% |
| Bird, in batches | 0.3 | 0.3594 | 1.00 | 0.86 | 1.00 | 0.1% |
| Nanbu | 0.3 | 0.2958 | 1.22 | 1.04 | 1.86 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2975 | 1.21 | 1.04 | 1.83 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2976 | 1.21 | 1.04 | 1.82 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.3136 | 1.15 | 0.98 | 1.50 | 0.0% |

torque, variable hard spheres: 1e+09 particles in 200 cells of 5000000

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, a thread to a cell | 0.3 | 7.685 | 0.06 | 1.00 | 0.03 | 0.1% |
| Bird, in batches | 0.3 | 0.4303 | 1.00 | 17.86 | 1.00 | 0.0% |
| Nanbu | 0.3 | 0.2955 | 1.46 | 26.01 | 3.03 | 0.0% |
| H-DSMC, 2nd order | 0.3 | 0.2967 | 1.45 | 25.91 | 2.97 | 0.0% |
| H-DSMC, 3rd order | 0.3 | 0.2976 | 1.45 | 25.83 | 2.93 | 0.0% |
| Nanbu, a step in 16 parts | 0.3 | 0.3095 | 1.39 | 24.83 | 2.50 | 0.0% |

torque, variable hard spheres: 1e+09 particles in 2000000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 345.3 | 1.00 |  |  |  |
| Nanbu | 0.3 | 287.9 | 1.20 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 288.5 | 1.20 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 290 | 1.19 |  |  |  |

torque, variable hard spheres: 1e+08 particles in 200000 cells of 500

| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |
|---|---|---|---|---|---|---|
| Bird, in batches | 0.3 | 57.56 | 1.00 |  |  |  |
| Nanbu | 0.3 | 45.69 | 1.26 |  |  |  |
| H-DSMC, 2nd order | 0.3 | 46.08 | 1.25 |  |  |  |
| H-DSMC, 3rd order | 0.3 | 47.21 | 1.22 |  |  |  |
