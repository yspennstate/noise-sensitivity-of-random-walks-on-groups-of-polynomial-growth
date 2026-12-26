# Noise sensitivity of random walks on groups of polynomial growth

Zenodo: [doi:10.5281/zenodo.25565656](https://doi.org/10.5281/zenodo.25565656) (all versions).

Yitzchak Shmalo

A random walk on a group is noise sensitive if resampling each step with a fixed positive probability makes the old and
the new position asymptotically independent in total variation. For walks with finitely supported steps and entropy
o(sqrt n), in particular on every group of polynomial growth, the paper proves that this holds if and only if the
subgroup H of elements reached at multiples of the period has no nonzero homomorphism to the real numbers. If there is
none, the distance to independence is O(h_n^2/n), where h_n is the entropy at time n. This answers a question of
Benjamini and Brieussel (ALEA 20, 2023) for walks on groups of polynomial growth. The case of aperiodic walks on
virtually abelian groups is due to Brieussel and Tanaka (2025).

A group G of polynomial growth has the property for all such walks if and only if G/G'' is finite. Symmetric walks on
infinite groups of polynomial growth are also entropy noise sensitive. Conjecture 1.6 of Benjamini and Brieussel, on the
first Grigorchuk group, stays open.

## Contents

- `paper.tex`, [`paper.pdf`](paper.pdf): the paper.
- `src/dihedral_exact.py`: exact joint laws for four walks on the infinite dihedral group (Table 1).
- `src/dihedral_output.txt`: its output for n up to 128.

## Running the program

Python 3 with NumPy is needed.

```
cd src
python dihedral_exact.py 128
```
