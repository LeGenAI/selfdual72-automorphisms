# The second program (Section 4.4, last item)

This program was written separately from the first one (`../production/`), starting from the description in the
paper, and shares no code with it. It recomputes the automorphism groups and the 119 classes, sets up the forms in its
own coordinates, and searches every class with a column-by-column search (`klein_search.c`). Build it with `make` in
the parent directory (this gives `klein_search`, `codecheck`, and `klein_search_v2`, a copy of `klein_search` under
the name the test scripts call).

Its notation: `D` is the code C_36 of the paper, `tau` the involution τ̄, `w = 1 + tau`, `t'_1..t'_r` the basis t_1,
..., t_r of C_36 / wC_36, `N` the span of the forms `eps_k + eps_{tau k}` (the κ_{k,τ̄k} of the paper), `Z` the
centraliser, `eps_T` the form κ_{Y_1} (`T` a transversal of the orbits of τ̄, the set Y_1 of Section 4.3), and
`c<code>_k<class>` a class (D, tau) (codes numbered as in `36-d8.magma`).

## The parametrisation

Let p = 18 − r, let a_1, ..., a_p be a basis of wD and u_1, ..., u_p words of D with w u_k = a_k, and let
t'_1, ..., t'_r represent a basis of D / wD. Then (t'_1, ..., t'_r, a_1, ..., a_p) is a basis of D, and a τ-invariant
symmetric form β is determined by

- S_kl = β(a_k, u_l), a symmetric p × p matrix (the first stage), and
- M_ij = β(t'_i, t'_j), a symmetric r × r matrix (the second stage),

because β(wD, wD) = 0 and β(a_k, z) = 0 for every z ∈ D^τ. Proof: τ-invariance gives β(τg, h) = β(g, τh), so
β(wg, h) = β(g, h) + β(g, τh) = β(g, wh). Hence β(wg, wh) = β(g, w²h) = 0, since w² = 1 + τ² = 0 over F_2, and
β(wg, z) = β(g, wz) = 0 for z ∈ D^τ. The same identity shows that S is symmetric: β(a_k, u_l) = β(u_k, a_l). Since
the kernel of w on D is D^τ (dimension r), D = ⟨u_1, ..., u_p⟩ ⊕ D^τ, so β(a_k, ·) is determined by the row k of S;
β(a_k, a_l) = 0; and β(t'_i, t'_j) = M_ij. So β ↦ (S, M) is injective. The dimensions agree: p(p+1)/2 + r(r+1)/2 is
90, 91, 94 for r = 9, 10, 11, the number of τ-invariant symmetric forms (Section 4.1 of the paper, and
`dim_check.py`), so every pair (S, M) occurs. `klein_prep.check_class_algebra` checks all of this numerically for
every class (`algebra_check.py`, `logs/algebra_check.log`).

(de) holds on wD automatically and is linear, so it is one condition per t'_i; it fixes the diagonal of M (or, if
1 ∉ wD, with t'_q = 1, the entries M_iq) as an affine function of S (see `klein_prep.py`). S is taken modulo the
restriction of N, with representatives that vanish at the pivot positions; its free coordinates are the first-stage
bits `x`. For a word v in the coset c of wD the row (β(v, g_l))_l on a basis of S_v is `R_v x + D_v (M c)`, which must
avoid the set `Bad_v` of rows of the form g ↦ e·g with e off v and wt(e) < (16 − wt v)/2.

## Files

| file | purpose |
|---|---|
| `gf2.py`, `nauty_tools.py`, `klein_prep.py` | GF(2) linear algebra; automorphism groups with `dreadnaut`; the parametrisation and the class files |
| `parse_codes.py` | reads `36-d8.magma` as text, checks the 41 codes → `data/codes36.json` |
| `aut_classes.py`, `aut_check2.py` | Aut(D) from the words of weight 8 and 10, and again from those of weight 10 and 12; the 119 classes → `data/classes36.json` |
| `dim_check.py`, `algebra_check.py` | dimension counts with the 171 Gram entries; numerical checks of the parametrisation |
| `write_classes.py`, `make_orders.py` | class files (`data/cls/`, and `data/cls_ord/` with the basis chosen by `klein_search -choose`; both large data, see `../LARGE_DATA.md`) |
| `klein_search.c` | the search: first stage over all `x`, orbits of Z (unless `-nosym`), then the columns of M, bit-parallel |
| `codecheck.c` | minimum weight of the words of C(β) over a word v (all 2^18 of them), weight distributions |
| `linear_consequences.py` | the linear consequences of the first-stage conditions (classes empty by them alone) |
| `q48_control.py`, `verify_q48.py` | the length-48 control with q48 and the Klein four groups of PSL(2,47) |
| `verify_conditions.py` | conditions against the minimum weights computed from the codes |
| `planted_test.py`, `planted_pairs.py` | planted forms |
| `zcheck.py`, `transversal_check.py` | the action of Z on the first stage; the translation by eps_T |
| `summarize.py` | `results_table.md` from the logs |
| `run_all.sh`, `run_nosym.sh`, `run_stage1.sh`, `run_extra.sh`, `run_condition_tests.sh`, `run_planted.sh`, `run_planted2.sh` | the complete runs, one process at a time |

`data/` holds the codes and classes, the chosen bases (`orders/`), the q48 data (`q48/`), the planted forms and the
solutions found for them (`planted/`), and the first-stage sets used by `zcheck.py` (`zcheck/`). `logs/` holds every
log of the complete runs. `results_table.md` lists every class: r, whether 1 ∈ wD, |Z|, the numbers of first-stage
and second-stage bits, the condition words, the first-stage assignments that satisfy their conditions, the orbit
representatives, the nodes, and the solutions and times with and without the orbits of Z.

## How to run

From this directory, after `make` in the parent directory:

```
python3 -I parse_codes.py PATH/36-d8.magma data/codes36.json     # optional; data/codes36.json is recorded
python3 -I aut_classes.py data/codes36.json data/classes36.json
python3 -I aut_check2.py data/classes36.json
python3 -I dim_check.py data/classes36.json 36
python3 -I write_classes.py data/classes36.json data/cls          # all 119 classes, default basis
sh run_all.sh          # choice of the basis, data/cls_ord/, and the search of all classes with the orbits of Z
sh run_nosym.sh        # the search of all classes without the orbits of Z
sh run_stage1.sh; sh run_extra.sh; sh run_condition_tests.sh; sh run_planted.sh; sh run_planted2.sh
python3 -I q48_control.py data/q48
for c in q48_V4_0 q48_V4_1; do ./klein_search data/q48/$c.cls -nosym -sols data/q48/${c}_nosym.sols
                               ./klein_search data/q48/$c.cls -sols data/q48/${c}_sym.sols; done
python3 -I verify_q48.py data/q48
```

These write into `data/` and `logs/` and so replace the recorded files; to compare, run them in a copy of this
directory (as `../run_quick_checks.sh` does). The search of all 119 classes took 245 s with the orbits of Z and 382 s
without, in one process.

## Results (recorded in `logs/`)

- 41 codes, the same groups from both sets of words, 119 classes, r = 9 / 10 / 11 for 84 / 31 / 4.
- No solution in any class, with or without the orbits of Z; the orbit sizes add up in every class.
- 50 classes have no first-stage assignment that satisfies the conditions of the words of wD (22 / 26 / 2 for
  r = 9 / 10 / 11); 7 of them are empty by the linear consequences alone.
- q48: for one of the two classes of Klein four groups, 192 forms without the orbits of Z and 96 with them; their
  images under Z are the 192; q48's own form is among them; all give doubly-even self-dual [48,24,12] codes.
- Planted forms: in each of 7 classes a random form, with the conditions it violates deleted, is found, with the fast
  and the naive search agreeing level by level. An eighth test, in class c24_k4 with a random first-stage value, did
  not finish within its limit of 900 s (`INCOMPLETE` in `logs/planted_tests_part2.log`).
- Conditions against the definition: 44 forms in 11 classes, 525,168 verdicts, all agree.
