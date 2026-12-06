"""Numerical checks of the parametrisation for all 119 classes
(klein_prep.check_class_algebra, two random forms per class): symmetry and
tau-invariance of beta, (de) on random words of D, beta((1+tau)D, (1+tau)D) = 0,
and the code C(beta) built from D and beta is self-dual, doubly even and
invariant under sigma and tau.

Usage: python3 -I algebra_check.py data/classes36.json > logs/algebra_check.log
"""
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from klein_prep import CodeData, KleinClass, check_class_algebra  # noqa: E402


def main():
    codes = json.load(open(sys.argv[1]))
    rng = random.Random(7)
    cnt = 0
    for code in codes:
        cd = CodeData(code["rows"], 36, 16)
        for cl in code["classes"]:
            kc = KleinClass(cd, cl["tau"])
            check_class_algebra(kc, rng, trials=2)
            cnt += 1
    print("algebra checks passed for", cnt, "classes")


if __name__ == "__main__":
    main()
