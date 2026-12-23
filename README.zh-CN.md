# 多元多项式矩阵的 Smith 型

[English](README.md) · **中文**

本项目用 Maple 计算多元多项式矩阵的 Smith 型。给定秩为 $r$ 的矩阵 $F$，程序返回其非零不变因子 $d_1\mid d_2\mid\cdots\mid d_r$ 及计算用时。各不变因子在相差非零常数倍的意义下唯一。程序不构造幺模变换矩阵。

满秩方阵可用 `Algorithm2` 递归计算。对于矩形矩阵或降秩矩阵，可用 `InvariantFactors` 按行列式因子求解。

## 快速开始

在 Maple 中将工作目录设为仓库根目录。程序使用 `LinearAlgebra` 和 `combinat` 包。输入多项式的系数应使用精确值，例如用 `1/2` 表示二分之一。

**加载前请保存当前会话中的结果。** `SmithForm.txt` 开头的 `restart:` 会清空当前会话。按以下顺序加载两个文件。

```maple
read "SmithForm.txt";
read "matrix_generation.txt";
```

以下示例用方案 A 生成一个三阶二元多项式矩阵，计算其不变因子并验证结果。

```maple
vars := [x, y]:
sample := MakeAData(3, vars, 6):
F := sample[1]:
diagEntries := sample[2]:
result := RunSmithTest("A", F, vars, diagEntries);
```

初始对角矩阵为 $D=\operatorname{diag}(x,xy,xy^2)$。由于 $x\mid xy\mid xy^2$，`result[1]` 中的三项应分别与 $x,xy,xy^2$ 相伴。`result[2]` 为递归算法的 CPU 用时，单位为秒。两项验证均通过时，程序会分别打印 `PASS`。

用行列式因子法计算同一个矩阵，可执行

```maple
reference := InvariantFactors(F);
```

## 两种计算方法

### 递归算法

`Algorithm2(F, vars)` 对应论文中的算法 2，要求 $F$ 为满秩方阵。`vars` 是有序变量列表，须包含 $F$ 中出现的全部变量，且各变量互不相同。

设当前变量为 $x_1,\ldots,x_k$。当 $k=1$ 时，直接调用一元 `SmithForm`。当 $k\geq 2$ 时，每层递归执行以下步骤。

1. 以列表末尾的 $x_k$ 为主变量，在 $K(x_1,\ldots,x_{k-1})[x_k]$ 上计算一元 Smith 型。清除分母后，取各不变因子关于 $x_k$ 的本原部分 $f_i$。
2. 将 $x_k$ 视为参数，对同一矩阵和前 $k-1$ 个变量递归计算。清除分母后，取各不变因子关于变量组 $x_1,\ldots,x_{k-1}$ 的本原部分 $g_i$。
3. 提取 $g_i$ 关于 $x_k$ 的容度，重构原环上的不变因子。

$$
d_i=\operatorname{cont}_{x_k}(g_i)\,f_i.
$$

对 $n$ 个变量，算法共调用 $n$ 次一元 `SmithForm`。`PrimPart(p, v)` 提取关于单个变量的本原部分，`MultiCont(p, vlist)` 计算关于整个变量组的容度。

### 行列式因子法

`InvariantFactors(F)` 适用于一般矩阵，可自动确定秩。令 $\Delta_0=1$，记 $\Delta_i$ 为 $F$ 的所有 $i$ 阶子式的最大公因子。第 $i$ 个非零不变因子为 $d_i=\Delta_i/\Delta_{i-1}$。

`KthDeterminantalDivisor(F, i)` 逐个计算该阶子式并更新最大公因子。一旦得到非零常数，程序就停止该阶的枚举。若 $i$ 是所有子式均为零的最小阶数，则矩阵的秩为 $i-1$。子式数量随矩阵阶数迅速增长，该方法适合核对小规模算例。

## 文件与测试矩阵

| 文件 | 内容 |
| --- | --- |
| [SmithForm.txt](SmithForm.txt) | 两种计算方法、辅助函数及验证程序 |
| [matrix_generation.txt](matrix_generation.txt) | 随机幺模矩阵及测试矩阵的构造程序 |
| [example.txt](example.txt) | 二元、三元和四元算例的 Maple 命令 |
| [test.txt](test.txt) | 36 个测试矩阵的 Maple 赋值语句 |
| [readme.txt](readme.txt) | 中文纯文本使用说明 |

**生成测试矩阵。** 各方案以对角矩阵 $D$ 和随机幺模矩阵 $U,V$ 构造 $F=UDV$，返回 `[F, diagEntries, U, V]`。其中 `diagEntries` 为 $D$ 的对角元列表。以 `MakeAData(3, vars, 6)` 为例，`3` 为矩阵阶数，`6` 为构造 $U$ 和 $V$ 时各自执行的初等变换次数。

- 方案 A 至 E 的构造函数依次为 `MakeAData`、`MakeBData`、`MakeCData`、`MakeDData` 和 `MakeEData`。
- 多元扩展方案的构造函数为 `MakeAProductData`、`MakeAAData` 和 `MakeBSumData`。

`example.txt` 含有中文标题和分隔线，请分段执行其中的 Maple 命令。加载程序后，可从 `randomize(123456);` 开始。

**使用已保存的矩阵。** 从 `test.txt` 复制所需矩阵的完整赋值语句，去掉行首的 Maple 提示符 `>` 后执行。矩阵名中第一个数字表示阶数，第二个数字表示变量个数。

| 变量列表 | 矩阵名 | 个数 |
| --- | --- | ---: |
| `[x, y]` | `F3_2v` 至 `F15_2v` | 13 |
| `[x, y, z]` | `F3_3v` 至 `F15_3v` | 13 |
| `[x, y, z, w]` | `F8_4v_A`、`F8_4v_B`、`F9_4v`、`F10_4v_A`、`F10_4v_B` 及 `F11_4v` 至 `F15_4v` | 10 |

例如，执行 `F8_3v` 的赋值语句后，可直接计算其不变因子。

```maple
Algorithm2(F8_3v, [x, y, z]);
```

## 结果验证

- `VerifyNecessaryConditions(F, d)` 检查各项的乘积是否与 $\det F$ 相伴，并检查相邻两项的整除关系。这两项必要条件不能单独确定 Smith 型。
- `VerifyAgainstDiagonal(d, diagEntries)` 利用 $F=UDV$ 与 $D$ 具有相同不变因子的性质，调用 `DiagonalInvariantFactors(diagEntries)` 独立计算 $D$ 的不变因子，再用 `AreAssociates` 逐项比较。即使初始对角元不满足整除关系，也可使用此方法。
- `RunSmithTest(name, F, vars, diagEntries)` 调用递归算法并执行上述两项验证。若手头只有矩阵 $F$，可直接调用 `Algorithm2`，再用 `VerifyNecessaryConditions` 检查结果。

## 计时方法

两种方法均返回 `[d, elapsed]`。`d` 为非零不变因子列表，`elapsed` 为 Maple 的 `time()` 测得的核心计算 CPU 用时，单位为秒。

递归算法累加各层一元 Smith 型计算、本原化、容度提取及重构的用时。行列式因子法统计子式计算、最大公因子计算及不变因子恢复的用时。两者均不计入测试矩阵生成、结果打印和独立验证的用时。
