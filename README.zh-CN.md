# 多元多项式矩阵的 Smith 型

用 Maple 计算多元多项式矩阵在 $K[x_1,\dots,x_k]$ 上的 **Smith 标准型**，也就是求它的 **不变因子** $d_1 \mid d_2 \mid \cdots \mid d_l$。

程序提供两种互相独立的方法：经典的行列式因子法，以及把多元问题归约为有理函数域上一元 `SmithForm` 计算的递归算法。

[English](README.md) · **中文**

---

## 两种方法

**经典方法。** 计算各阶行列式因子 $\Delta_k$（全部 $k$ 阶子式的最大公因子），再由 $d_k = \Delta_k / \Delta_{k-1}$ 得到不变因子。它支持一般矩形矩阵，能自动识别秩，但需要枚举所有子式，只适合规模较小的矩阵，在本项目中主要作为正确性参照。

**递归算法（算法 2）。** 给定变量组 $(x_1,\dots,x_k)$，依次执行：

1. 在分式域 $K(x_1,\dots,x_{k-1})[x_k]$ 上计算 $F$ 的一元 Smith 型；
2. 保留各对角元关于 $x_k$ 的本原部分；
3. 对同一矩阵在变量组 $(x_1,\dots,x_{k-1})$ 上递归；
4. 把递归结果规范化为关于该变量组的本原多项式；
5. 提取关于 $x_k$ 的容度，重构 $d_i = a_i f_i$。

算法只给出对角型，不构造幺模变换矩阵。

---

## 运行环境

- 需要 Maple，并用到 `LinearAlgebra`、`combinat` 两个程序包。
- 输入须为精确数据：有理系数多项式，或 Maple 能精确化简的有理函数表达式。

---

## 快速开始

在包含这些文件的目录下启动 Maple，依次读入：

```maple
read "matrix_generation.txt";   # 测试矩阵生成程序
read "SmithForm.txt";           # 算法与检查程序
read "example.txt";             # 可选：运行全部示例
```

然后构造一个样本，一次调用即可完成测试：

```maple
vars   := [x, y]:
sample := MakeAData(8, vars, 16):          # 返回 [F, D, U, V]
F      := sample[1]:

RunSmithTest("方案 A，8 阶", F, vars, sample[2]);
```

`RunSmithTest` 会打印不变因子、计算时间，以及两个验证程序的结果。

> **注意加载顺序。** `SmithForm.txt` 与 `matrix_generation.txt` 开头都有 `restart:`。如果在 `SmithForm.txt` 之后加载 `matrix_generation.txt`，后者的 `restart` 会清掉前面已定义的函数。建议先读 `matrix_generation.txt`，或者删掉其中一个文件开头的 `restart:`。（`readme.txt` 与 `example.txt` 里给出的是相反的顺序。）

---

## 文件说明

| 文件 | 内容 |
| --- | --- |
| `SmithForm.txt` | 两种算法、辅助函数，以及全部验证程序。 |
| `matrix_generation.txt` | 随机测试矩阵生成程序，按 $F = U \cdot D \cdot V$ 构造，其中 $U, V$ 为幺模矩阵、$D$ 为指定对角矩阵。保留方案 A–E 与多元扩展部分，不含原脚本末尾的稠密矩阵实验。 |
| `example.txt` | 完整示例：加载程序、生成矩阵、运行两种方法、计时并独立验证。 |
| `test.txt` | 论文中使用的 36 个测试矩阵，保存为 Maple 会话记录。 |
| `readme.txt` | 原始中文说明，内容已并入本文件，保留备查。 |

---

## 函数一览

**核心算法**

- `InvariantFactors(A)` → `[d, elapsed]`。任意矩阵的非零不变因子，自动识别秩。
- `Algorithm2(F, vars)` → `[d, elapsed]`。方阵且满秩时的全部不变因子。
- `KthDeterminantalDivisor(A, k)` → $\Delta_k$，采用流式 gcd 更新，不保存子式列表。

**辅助函数**

- `PrimPart(p, v)` —— `p` 关于变量 `v` 的本原部分。
- `MultiCont(p, vlist)` —— `p` 关于整个变量组的容度。
- `AreAssociates(p, q)` —— 判断 `p`、`q` 是否相差非零常数倍。

**结果验证**

- `VerifyNecessaryConditions(F, diaglist)` —— 检查乘积与 $\det F$ 是否相伴，以及整除链。
- `DiagonalInvariantFactors(diagEntries)` —— 对角矩阵的真正不变因子，只需对角子式。
- `VerifyAgainstDiagonal(computed, diagEntries)` —— 与上述理论真值逐项比较。
- `RunSmithTest(name, F, vars, diagEntries)` —— 运行 `Algorithm2` 并执行两项检查。

**矩阵生成**

`BuildSample`、`LightUnimodular`、`LightPoly`，以及各方案构造函数 `MakeAData`、`MakeBData`、`MakeCData`（二元），`MakeDData`、`MakeEData`（三元），`MakeAProductData`、`MakeAAData`、`MakeBSumData`（四元）。

---

## 测试矩阵

`test.txt` 收录论文中使用的 36 个矩阵，按 Maple 会话格式保存（每行带 `>` 提示符）。命名为 `F{n}_{k}v`，`n` 是阶数，`k` 是涉及变量个数：

- `F3_2v` … `F15_2v`，13 个二元矩阵，变量取 `[x, y]`；
- `F3_3v` … `F15_3v`，13 个三元矩阵，变量取 `[x, y, z]`；
- `F8_4v_A`、`F8_4v_B`、`F9_4v`、`F10_4v_A`、`F10_4v_B`、`F11_4v` … `F15_4v`，10 个四元矩阵，变量取 `[x, y, z, w]`。

文件保留了提示符，建议逐行粘贴执行；若想用 `read` 一次性读入，需先去掉行首的 `> `。

```maple
Algorithm2(F8_3v, [x, y, z]);
```

---

## 结果如何验证

所有样本都按 $F = U \cdot D \cdot V$ 生成，$U, V$ 幺模，因此 $F$ 与 $D$ 的不变因子相同。生成程序会同时返回 $D$ 的对角元列表，作为独立的理论真值：

```maple
VerifyAgainstDiagonal(d_computed, diagEntries);
```

它先精确算出该对角矩阵的不变因子，再与新算法的输出逐项按相伴关系比较。

`VerifyNecessaryConditions` 较弱，只检查 $\prod_i d_i$ 与 $\det F$ 相伴、以及整除链成立。这两项是必要条件而非充分条件，单独通过并不能证明 Smith 型正确。

---

## 关于计时

所有时间均用 Maple 的 `time()` 计量，只统计核心计算：

- 经典方法 —— 子式行列式、最大公因子、不变因子恢复；不含输入与结果打印；
- 递归算法 —— 各层的 `SmithForm`、本原化、容度提取与重构，递归累加；不含 `printf` 输出。

---

## 适用范围与限制

- `Algorithm2` 要求 $F$ 为方阵且满秩，`vars` 为互不相同的变量列表，并包含 $F$ 中出现的全部变量。
- `Algorithm2` 只给出对角型，不给出变换矩阵。
- 经典方法的开销随矩阵阶数指数增长，是正确性参照实现，不是高效求解器。
- 结果在相差非零常数倍的意义下确定，比较时请用 `AreAssociates`。

---

[English](README.md)
