#!/bin/bash
# Extra checks, one process at a time: algebra checks of the parametrisation,
# linear consequences of the first-stage conditions (comparison with the
# paper, Table 3), the semantic check of the action of Z, and the extra symmetry
# eps_T on the 69 classes with a nonempty first stage (and 4 empty ones).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
nice python3 -I algebra_check.py data/classes36.json > logs/algebra_check.log 2>&1 || echo FAILED >> logs/algebra_check.log
nice python3 -I linear_consequences.py data/cls > logs/linear_consequences.log 2>&1 || echo FAILED >> logs/linear_consequences.log
nice python3 -I zcheck.py c04_k4 c16_k2 c21_k8 c24_k2 c26_k2 c22_k2 c34_k4 c01_k2 c41_k0 c40_k0 \
  > logs/zcheck.log 2>&1 || echo FAILED >> logs/zcheck.log
echo DONE >> logs/zcheck.log
nice python3 -I transversal_check.py c01_k0 c01_k1 c01_k2 c02_k0 c03_k0 c04_k1 c04_k2 c04_k3 c04_k4 c08_k0 c08_k1 c10_k0 c10_k1 c11_k0 c12_k3 c12_k4 c12_k5 c13_k0 c14_k0 c15_k0 c15_k1 c15_k2 c15_k3 c16_k0 c16_k1 c16_k2 c18_k0 c19_k1 c19_k2 c19_k3 c20_k0 c20_k1 c20_k2 c20_k3 c21_k0 c21_k2 c21_k3 c21_k4 c21_k5 c21_k8 c22_k0 c22_k2 c23_k0 c24_k1 c24_k2 c26_k0 c26_k1 c26_k2 c27_k0 c27_k1 c27_k2 c27_k3 c28_k0 c31_k1 c33_k0 c33_k1 c33_k2 c34_k0 c34_k1 c34_k4 c35_k0 c35_k1 c35_k2 c36_k0 c37_k0 c37_k1 c38_k0 c39_k0 c41_k0  c09_k0 c40_k0 c24_k4 c04_k7 \
  > logs/transversal_check.log 2>&1 || echo FAILED >> logs/transversal_check.log
echo DONE >> logs/transversal_check.log
