# Optional design experiment

Run the following commands in this folder with NumPy installed. The temporary train file is about 400 MB.

```sh
g++ -std=c++20 -Ofast -march=native -fopenmp learn.cpp -o learn
OMP_NUM_THREADS=8 ./learn 5000000 > train
OPENBLAS_NUM_THREADS=1 python3 reg.py
```

The simulation is exploratory. It has no role in verifying the prices. The pseudorandom generator uses a fixed seed for each of eight workers. Different compilers, standard libraries, flags or thread counts can affect the pilot.

The design samples reciprocal remaining time v log-uniformly up to exp(2.1). Within a window of width 10, the generator proposes old Poisson points above a simple time-dependent cutoff 1.68+0.35t. An additional candidate has scaled height x sampled between 1.46 and 2.91. Keep samples for which the reference gap z is between -0.14 and 0.27, resampling the old points and x for fixed v. This design concentrates on offers near an action change. It does not purport to sample the conditional law of surviving histories under the final policy.

After inserting the candidate, the trial policy uses a constant residual correction of 0.07 and a finite look-ahead of eleven geometric blocks. It estimates the gain over the width-two reference by summing signed deviations, as described in the note. The high tail outside the simulated window enters through its conditional mean. The trial after insertion differs from the fitted final rule.

Each record contains twenty float32 words. Words 0 through 12 contain v, x, z, number below x, largest old height below x or zero, least old height above x or 10, sum of old heights below x, tail contribution above x, second-power sum of K with tail, sum of positive parts of 1-y/2, sampled gain, indicator of reaching the end, and block count. The other words are zero.

reg.out contains the weighted fits. The fourth line with 13 regressors was used. The time variable is 1-1/v. For the final rule we dropped the small term in the number below x, rounded the remaining coefficients, solved the approximate indifference equation for the residual, and bounded extrapolation. Thus the policy specification in run.cpp is fixed. Fitting again is not a prerequisite for evaluating it.

