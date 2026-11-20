# Smith Form of Multivariate Polynomial Matrices

Maple code for computing the **Smith normal form** of a multivariate polynomial matrix over $K[x_1,\dots,x_k]$ — that is, for finding its **invariant factors** $d_1 \mid d_2 \mid \cdots \mid d_l$.

Two independent methods are provided: the classical determinantal-divisor method, and a recursive algorithm that reduces the multivariate problem to univariate `SmithForm` computations over a rational function field.

**English** · [中文说明](README.zh-CN.md)

---

## Methods

**Classical method.** Compute the determinantal divisors $\Delta_k$ — the gcd of all $k \times k$ minors — and recover $d_k = \Delta_k / \Delta_{k-1}$. It accepts general rectangular matrices and detects the rank on its own, but it enumerates every minor, so it stays practical only for small sizes. Its role in this project is to serve as a correctness reference.

**Recursive method (Algorithm 2).** Given variables $(x_1,\dots,x_k)$, it

1. computes the univariate Smith form of $F$ over the fraction field $K(x_1,\dots,x_{k-1})[x_k]$;
2. keeps the primitive part of each diagonal entry with respect to $x_k$;
3. recurses on the same matrix with the shorter variable list $(x_1,\dots,x_{k-1})$;
4. normalizes the recursive output to be primitive with respect to that variable group;
5. takes the content in $x_k$ and reconstructs $d_i = a_i f_i$.

The result is the diagonal form only. No unimodular transformation matrices are produced.

---

## Requirements

- Maple, with the `LinearAlgebra` and `combinat` packages.
- Exact input: polynomials with rational coefficients, or rational functions Maple can normalize exactly.

---

## Getting started

Open Maple in this directory and load the files:

```maple
read "matrix_generation.txt";   # sample constructors
read "SmithForm.txt";           # algorithms and checks
read "example.txt";             # optional: run every worked example
```

Then build a sample and test it in one call:

```maple
vars   := [x, y]:
sample := MakeAData(8, vars, 16):          # returns [F, D, U, V]
F      := sample[1]:

RunSmithTest("scheme A, 8x8", F, vars, sample[2]);
```

`RunSmithTest` prints the invariant factors, the computation time, and the outcome of both verification routines.

> **Load order matters.** Both `SmithForm.txt` and `matrix_generation.txt` begin with `restart:`. Loading `matrix_generation.txt` *after* `SmithForm.txt` clears the procedures defined earlier, so load `matrix_generation.txt` first — or delete the leading `restart:` line from one of the files. (`readme.txt` and `example.txt` list the opposite order.)

---

## Repository layout

| File | Contents |
| --- | --- |
| `SmithForm.txt` | Both algorithms, the helper routines, and every verification routine. |
| `matrix_generation.txt` | Random test-matrix generators, building $F = U \cdot D \cdot V$ with unimodular $U, V$ and prescribed diagonal $D$. Keeps schemes A–E and the multivariate extensions; the dense-matrix experiment block of the original script is omitted. |
| `example.txt` | A worked example: load the code, build samples, run both methods, time them, verify independently. |
| `test.txt` | The 36 test matrices from the accompanying paper, stored as a Maple session transcript. |
| `readme.txt` | The original Chinese usage notes, superseded by these READMEs. |

---

## Functions

**Core**

- `InvariantFactors(A)` → `[d, elapsed]`. Nonzero invariant factors of any matrix; rank detected automatically.
- `Algorithm2(F, vars)` → `[d, elapsed]`. Invariant factors of a square full-rank matrix.
- `KthDeterminantalDivisor(A, k)` → $\Delta_k$, with a streaming gcd update so that no list of minors is stored.

**Helpers**

- `PrimPart(p, v)` — primitive part of `p` with respect to `v`.
- `MultiCont(p, vlist)` — content of `p` with respect to a whole group of variables.
- `AreAssociates(p, q)` — whether `p` and `q` differ by a nonzero constant.

**Verification**

- `VerifyNecessaryConditions(F, diaglist)` — checks the product against $\det F$, and the divisibility chain.
- `DiagonalInvariantFactors(diagEntries)` — true invariant factors of a diagonal matrix, using diagonal minors only.
- `VerifyAgainstDiagonal(computed, diagEntries)` — entrywise comparison against that ground truth.
- `RunSmithTest(name, F, vars, diagEntries)` — runs `Algorithm2` plus both checks.

**Sample generation**

`BuildSample`, `LightUnimodular`, `LightPoly`, and the scheme builders `MakeAData`, `MakeBData`, `MakeCData` (two variables), `MakeDData`, `MakeEData` (three variables), `MakeAProductData`, `MakeAAData`, `MakeBSumData` (four variables).

---

## Test matrices

`test.txt` holds the 36 matrices used in the paper, saved as a Maple session transcript with `>` prompts. Names follow `F{n}_{k}v`, where `n` is the size and `k` the number of variables:

- `F3_2v` … `F15_2v` — 13 matrices in two variables, use `[x, y]`;
- `F3_3v` … `F15_3v` — 13 matrices in three variables, use `[x, y, z]`;
- `F8_4v_A`, `F8_4v_B`, `F9_4v`, `F10_4v_A`, `F10_4v_B`, `F11_4v` … `F15_4v` — 10 matrices in four variables, use `[x, y, z, w]`.

Because the file keeps the prompts, paste statements interactively. To `read` it as a script, strip the leading `> ` first.

```maple
Algorithm2(F8_3v, [x, y, z]);
```

---

## How the results are checked

Every sample is built as $F = U \cdot D \cdot V$ with $U, V$ unimodular, so $F$ and $D$ share the same invariant factors. The generators therefore return the diagonal entries of $D$ along with $F$, which gives an independent ground truth:

```maple
VerifyAgainstDiagonal(d_computed, diagEntries);
```

This computes the invariant factors of the diagonal matrix exactly and compares them entry by entry, up to associates.

`VerifyNecessaryConditions` is deliberately weaker. It only checks that $\prod_i d_i$ is associated to $\det F$ and that the divisibility chain holds. Both conditions are necessary but not sufficient, so passing this check alone does not prove the answer correct.

---

## Timing

All timings use Maple's `time()` and cover core computation only:

- classical method — minor determinants, gcds, and recovery of the invariant factors; input and output printing excluded;
- recursive method — `SmithForm`, primitive-part and content extraction, and reconstruction at each level, summed over the recursion; `printf` excluded.

---

## Limitations

- `Algorithm2` requires a square, full-rank matrix and a list of distinct variables that contains every variable occurring in `F`.
- `Algorithm2` returns the diagonal form only, not the transforming matrices.
- The classical method grows exponentially with the matrix size. It is a reference implementation, not a fast solver.
- Results are defined up to multiplication by a nonzero constant; compare them with `AreAssociates`.

---

[中文说明](README.zh-CN.md)
