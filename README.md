# Eta-quotients of dual weights

This repository contains the code and tables for the finite search in Section 4 of the paper on primitive eta-quotients whose derivatives are eta-quotients up to a constant.

We write $D=q\,d/dq$ and look for identities

$$
D^k f=Cg,\qquad
f(z)=\prod_{\delta\mid N}\eta(\delta z)^{r_\delta},\qquad
g(z)=\prod_{\delta\mid N}\eta(\delta z)^{s_\delta}.
$$

The active indices of $f$ have greatest common divisor 1 and least common multiple $N$. The paper proves the bounds $N\mid 25200$ and $1\leq k\leq 5$ and gives the formula for the change in order at a cusp. These are inputs to the computation.

## Reproduce the results

Run the following commands in the repository root with Python 3.10 or later. The Python programs use only the standard library.

    python test_reproduce.py
    python check_rank.py
    python verify_3600.py

The first command reruns the classification in a temporary directory, compares the generated tables with the reference files and checks the identities. The second verifies the dimension calculation for all 10,032 choices from Step 2. The third checks the example at level 3600. The additional C++ enumeration is described below.

| Order of differentiation | Choices in Step 2 | Lines in Step 3 | Representatives verified in Step 4 |
| ---: | ---: | ---: | ---: |
| 1 | 9,991 | 203 | 203 |
| 2 | 37 | 4 | 4 |
| 3 | 2 | 0 | 0 |
| 4 | 1 | 0 | 0 |
| 5 | 1 | 0 | 0 |

To keep the generated tables, run

    python classify.py --out results
    python check_cusps.py results/solutions.csv

The output directory is created if necessary. Running the same command again replaces the two generated tables in that directory.

## Files and conventions

| File | Contents |
| --- | --- |
| [classify.py](classify.py) | The four steps of the search, using integer and rational arithmetic |
| [check_rank.py](check_rank.py) | A separate elimination of the equations from Steps 2 and 3 |
| [check_cusps.py](check_cusps.py) | Verification of the identities from the exponent vectors and constants |
| [test_reproduce.py](test_reproduce.py) | Tests of the counts, identities and correspondence with Aygin and Toh |
| [counts.csv](counts.csv) | Counts by level and derivative order, including the maximum dimension before the weight condition |
| [solutions.csv](solutions.csv) | The 207 normalized representatives, with columns N, k, r, s and C |
| [aygin_toh_index.csv](aygin_toh_index.csv) | Labels from Table 2 of Aygin and Toh, row numbers in the solution table and scaling factors |
| [choices_3600.csv](choices_3600.csv) | The 63 choices of endpoints and cancellation cases at level 3600, with all 45 weights |

The vectors $r$ and $s$ list the exponents in increasing order of the positive divisors of $N$, including zeros. For example, the row

    2,2,-4 2,-12 18,4

gives

$$
D^2\left(\frac{\eta(2z)^2}{\eta(z)^4}\right)
=4\frac{\eta(2z)^{18}}{\eta(z)^{12}}.
$$

For $k=1$, we take $r$ with relatively prime entries and first nonzero entry positive. Each nonzero integer $m$ gives the identity with vectors $mr$ and $s+(m-1)r$ and constant $mC$. The row numbers in the correspondence table start at 1 and exclude the header. The tests use the supplied transcription of the published list.

## What the checks establish

The rank check uses the choices and weights from the first two steps of the search. It reconstructs the equations and performs integer row operations over the rationals without imposing the nonzero conditions. It checks that no set of rows of total weight at least $k\psi(N)/6$ leaves a space of dimension greater than one.

The cusp check reads the solution table independently of the search. It computes $b=s-r$, checks the modularity conditions for $g/f$ of weight $2k$, and verifies $M_Nb=24J$ at every cusp denominator. It recomputes $J$ from the support of $f$ using the formula in Section 3, including both corrections at 2. It also checks the constant from the leading term. The proof that these checks imply the identities is given in Step 4.

## Optional exhaustive check at level 3600

The script [verify_3600.py](verify_3600.py) first counts the admissible sets of cusp denominators by coefficient extraction. To examine the individual combinations, compile [enumerate_3600.cpp](enumerate_3600.cpp) with a C++17 compiler and rerun the script.

On Windows with MinGW, run

    g++ -O3 -std=c++17 enumerate_3600.cpp -o enumerate_3600.exe
    python verify_3600.py --enumerate

On Linux or macOS, run

    c++ -O3 -std=c++17 enumerate_3600.cpp -o enumerate_3600
    python3 verify_3600.py --enumerate

The C++ program combines two groups of divisors by their weights and checks the 18 disjoint pairs of rows. Across all 63 choices, 1,941,265,392 combinations satisfy the weight equation and none passes the pair conditions. The Python driver checks the count for each choice separately.

## References

* D. Choi, B. Kim and S. Lim, *Pairs of eta-quotients with dual weights and their applications*, Advances in Mathematics **355** (2019), 106779, Section 4.
* Z. S. Aygin and P. C. Toh, *When is the derivative of an eta quotient another eta quotient?*, Journal of Mathematical Analysis and Applications **480** (2019), 123366, Table 2.
