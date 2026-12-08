# The typical size of the coefficients of two fifth order mock theta functions

Paper by Sarvananda (sarvananda.badrika@proton.me).

Let f_0 and f_1 be Ramanujan's fifth order mock theta functions, and let a_i(N) be the coefficient of q^N in (q;q)_∞ f_i(q). Call N admissible if 40N+1 (for i = 0) or 40N+9 (for i = 1) is the norm of an ideal of Q(√10). If N is not admissible, then a_i(N) = 0.

## Results

1. **Size.** For almost all admissible N, |a_i(N)| = (log N)^(γ+o(1)) with γ = ½ log(4/π) = 0.1207...
2. **Nonvanishing.** Almost all admissible coefficients are nonzero. The number of N ≤ X with a_i(N) ≠ 0 is asymptotic to C·X/√(log X), with an explicit constant C = 1.95...

## Contents

- `paper/`: PDF and LaTeX source
- `verification/verify_formulas.py`: checks the formulas of Section 3 (Python 3, no packages)
- `verification/count_nonzero.c`: counts nonzero coefficients for N < 3·10^7 and computes C

The proofs do not depend on these computations.

```
python3 verification/verify_formulas.py
gcc -O2 -o count_nonzero verification/count_nonzero.c -lm && ./count_nonzero
```

Output of `verify_formulas.py`:

```
0 [1, 0, -3, 1, 0, 0, 0, 2, 2, -1, -2, 1, 0, 0] True
1 [1, -1, 0, -2, 1, 0, 2, -1, 0, 2, 0, 0, -2, 1] True
L,h 3.6368929184641337 0.7454981544974042
p3^2 gen (13, -4, 9)
s by class {3: {1}, 13: {-1}, 37: {-1}, 1: {1}, 27: {1}, 31: {-1}, 39: {-1}, 9: {1}}
fourier tests 2400 max diff 9.853229343548264e-15
Lemma 3.2(2) tests [600, 600] nonzero 811 bad 0
```

Output of `count_nonzero` (k is the number of different split primes dividing m):

```
 N<300000 adm 146301 nz 87441
i=0 adm=12889617 nonzero=7694722 nonadm-with-nonzero=0
  k=0 adm=1868 frac nz=1.0000 mean log|a| (nz)=0.000
  k=1 adm=3993022 frac nz=0.4103 mean log|a| (nz)=0.692
  k=2 adm=5704519 frac nz=0.7060 mean log|a| (nz)=0.795
  k=3 adm=2696258 frac nz=0.6339 mean log|a| (nz)=1.071
  k=4 adm=469080 frac nz=0.6393 mean log|a| (nz)=1.069
  k=5 adm=24692 frac nz=0.7372 mean log|a| (nz)=1.063
  k=6 adm=178 frac nz=0.8315 mean log|a| (nz)=1.331
 N<300000 adm 146350 nz 87475
i=1 adm=12889679 nonzero=7694614 nonadm-with-nonzero=0
  k=0 adm=1849 frac nz=1.0000 mean log|a| (nz)=0.000
  k=1 adm=3992349 frac nz=0.4102 mean log|a| (nz)=0.692
  k=2 adm=5706186 frac nz=0.7060 mean log|a| (nz)=0.795
  k=3 adm=2694956 frac nz=0.6339 mean log|a| (nz)=1.071
  k=4 adm=469546 frac nz=0.6389 mean log|a| (nz)=1.069
  k=5 adm=24611 frac nz=0.7320 mean log|a| (nz)=1.066
  k=6 adm=182 frac nz=0.8242 mean log|a| (nz)=1.373
L1=1.150087 C=1.952648  C X/sqrt(log 40X)=12811915
```
