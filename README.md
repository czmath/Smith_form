# Smith Form of Multivariate Polynomial Matrices

**English** · [中文说明](README.zh-CN.md)

This Maple package computes the Smith form of a multivariate polynomial matrix. For a matrix $F$ of rank $r$, it returns the nonzero invariant factors $d_1\mid d_2\mid\cdots\mid d_r$ and the computation time. Each invariant factor is unique up to a nonzero constant multiple. The package does not construct unimodular transformation matrices.

Use `Algorithm2` for full-rank square matrices. For rectangular or rank-deficient matrices, use `InvariantFactors` to compute the invariant factors from the determinantal divisors.

## Quick start

Set Maple's working directory to the repository root. The code uses the `LinearAlgebra` and `combinat` packages. Use exact polynomial coefficients, such as `1/2` for one half.

**Save any results you need before loading the code.** The initial `restart:` in `SmithForm.txt` clears the current Maple session. Load the two files in this order.

```maple
read "SmithForm.txt";
read "matrix_generation.txt";
```

This example uses scheme A to generate a three-by-three bivariate polynomial matrix, compute its invariant factors and check the result.

```maple
vars := [x, y]:
sample := MakeAData(3, vars, 6):
F := sample[1]:
diagEntries := sample[2]:
result := RunSmithTest("A", F, vars, diagEntries);
```

The initial diagonal matrix is $D=\operatorname{diag}(x,xy,xy^2)$. Since $x\mid xy\mid xy^2$, the three entries in `result[1]` should be associates of $x,xy,xy^2$, respectively. The value in `result[2]` is the CPU time of the recursive algorithm in seconds. Each successful check prints `PASS`.

To run the determinantal-divisor method on the same matrix, use

```maple
reference := InvariantFactors(F);
```

## Methods

### Recursive algorithm

`Algorithm2(F, vars)` implements Algorithm 2 of the paper for a full-rank square matrix $F$. The ordered list `vars` must contain every variable occurring in $F$, with no duplicates.

Let $x_1,\ldots,x_k$ be the current variables. For $k=1$, the algorithm calls the univariate `SmithForm` routine directly. For $k\geq 2$, each level proceeds as follows.

1. Take the last variable $x_k$ as the main variable and compute the univariate Smith form over $K(x_1,\ldots,x_{k-1})[x_k]$. Clear denominators and take the primitive part $f_i$ of each invariant factor with respect to $x_k$.
2. Treat $x_k$ as a parameter and recurse on the same matrix with the first $k-1$ variables. Clear denominators and take the primitive part $g_i$ of each returned factor with respect to the group $x_1,\ldots,x_{k-1}$.
3. Extract the content of $g_i$ with respect to $x_k$ to recover the invariant factor over the original ring.

$$
d_i=\operatorname{cont}_{x_k}(g_i)\,f_i.
$$

For $n$ variables, the algorithm makes $n$ calls to univariate `SmithForm`. The helper `PrimPart(p, v)` extracts the primitive part with respect to one variable. The helper `MultiCont(p, vlist)` computes the content with respect to a group of variables.

### Determinantal-divisor method

`InvariantFactors(F)` accepts general matrices and determines the rank automatically. Set $\Delta_0=1$ and let $\Delta_i$ be the greatest common divisor of all minors of order $i$ of $F$. The $i$th nonzero invariant factor is $d_i=\Delta_i/\Delta_{i-1}$.

`KthDeterminantalDivisor(F, i)` computes one minor at a time and updates the running gcd. It stops scanning minors of that order as soon as the gcd is a nonzero constant. If $i$ is the first order for which all minors vanish, the rank is $i-1$. The number of minors grows rapidly with matrix size, so this method is most useful for checking small examples.

## Files and test matrices

| File | Contents |
| --- | --- |
| [SmithForm.txt](SmithForm.txt) | Both algorithms, helper functions and verification routines |
| [matrix_generation.txt](matrix_generation.txt) | Generators for random unimodular matrices and test matrices |
| [example.txt](example.txt) | Maple commands for examples in two, three and four variables |
| [test.txt](test.txt) | Maple assignments for 36 test matrices |
| [readme.txt](readme.txt) | Plain-text instructions in Chinese |

**Generate a matrix.** Each scheme constructs $F=UDV$ from a diagonal matrix $D$ and random unimodular matrices $U,V$. It returns `[F, diagEntries, U, V]`, where `diagEntries` lists the diagonal entries of $D$. In `MakeAData(3, vars, 6)`, the matrix order is `3` and the generator uses `6` elementary operations for each of $U$ and $V$.

- Schemes A through E use `MakeAData`, `MakeBData`, `MakeCData`, `MakeDData` and `MakeEData`, respectively.
- The additional multivariate schemes use `MakeAProductData`, `MakeAAData` and `MakeBSumData`.

The file `example.txt` contains Chinese headings and separators. Run its Maple commands section by section. Once the program files are loaded, start with `randomize(123456);`.

**Use a saved matrix.** Copy the complete assignment for the chosen matrix from `test.txt`, remove the leading Maple prompt `>` and execute the assignment. The first number in each name gives the matrix order and the second gives the number of variables.

| Variable list | Matrix names | Count |
| --- | --- | ---: |
| `[x, y]` | `F3_2v` through `F15_2v` | 13 |
| `[x, y, z]` | `F3_3v` through `F15_3v` | 13 |
| `[x, y, z, w]` | `F8_4v_A`, `F8_4v_B`, `F9_4v`, `F10_4v_A`, `F10_4v_B` and `F11_4v` through `F15_4v` | 10 |

For example, after executing the assignment for `F8_3v`, run

```maple
Algorithm2(F8_3v, [x, y, z]);
```

## Verification

- `VerifyNecessaryConditions(F, d)` checks that the product of the entries is an associate of $\det F$ and that each entry divides the next. These necessary conditions alone do not determine the Smith form.
- `VerifyAgainstDiagonal(d, diagEntries)` uses the fact that $F=UDV$ and $D$ share the same invariant factors. It computes the factors of $D$ independently with `DiagonalInvariantFactors(diagEntries)` and compares corresponding entries using `AreAssociates`. This check also works when the initial diagonal entries do not form a divisibility chain.
- `RunSmithTest(name, F, vars, diagEntries)` runs the recursive algorithm and both checks. If only $F$ is available, call `Algorithm2` directly and check the result with `VerifyNecessaryConditions`.

## Timing

Both methods return `[d, elapsed]`. The list `d` contains the nonzero invariant factors. The value `elapsed` is the CPU time in seconds measured by Maple's `time()` for the core computation.

The recursive algorithm sums the time spent on univariate Smith forms, primitive parts, content extraction and reconstruction across all levels. The determinantal-divisor method times the computation of minors, gcds and invariant factors. Both timings exclude matrix generation, printed output and independent verification.
