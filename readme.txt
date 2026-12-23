多元多项式矩阵 Smith 型计算程序
================================

一、程序与数据
--------------

SmithForm.txt
    提供递归算法 Algorithm2、行列式因子法 InvariantFactors 及结果验证程序。

matrix_generation.txt
    给定对角矩阵 D，随机生成幺模矩阵 U 和 V，构造测试矩阵 F = U.D.V。
    各构造函数返回 [F, diagEntries, U, V]，其中 diagEntries 为 D 的对角元列表。

example.txt
    给出二元、三元和四元多项式矩阵的构造、计算及验证示例。

test.txt
    收录 Maple 会话格式的测试矩阵。使用时，复制所需矩阵的赋值语句，
    略去行首的 Maple 提示符 >。

二、加载与运行
--------------

将 Maple 的工作目录设为程序所在目录，依次执行以下命令。
SmithForm.txt 开头的 restart 会清空当前会话，加载前请保存已有结果。

    read "SmithForm.txt";
    read "matrix_generation.txt";

以下示例生成一个三阶二元多项式矩阵，计算其不变因子并核验结果。

    vars := [x, y]:
    sample := MakeAData(3, vars, 6):
    F := sample[1]:
    diagEntries := sample[2]:
    result := RunSmithTest("A", F, vars, diagEntries);

方案 A 的初始对角元依次为 x、x*y、x*y^2，已满足整除关系。
计算所得的三个不变因子应与它们逐项相伴。

若要用行列式因子法计算同一矩阵，执行

    reference := InvariantFactors(F);

其他示例见 example.txt。该文件含有中文标题和分隔线，请分段执行其中的
Maple 命令。已加载程序后，可从设置随机种子的命令开始。

三、计算方法与适用范围
----------------------

Algorithm2(F, vars)
    对应论文中的算法 2，适用于满秩方阵。vars 为互不相同的变量组成的
    有序列表，须包含 F 中出现的全部变量。每层递归取列表末尾的变量
    为主变量，计算一元 Smith 型，再通过本原化与容度提取重构不变因子。
    程序只返回不变因子及用时，不构造幺模变换矩阵。

InvariantFactors(F)
    适用于一般矩形矩阵，可自动确定秩。程序按阶枚举子式，逐次更新
    最大公因子。若最大公因子为非零常数，则停止该阶的枚举。

两种方法均使用精确算术，返回 [d, elapsed]。d 为非零不变因子列表，
elapsed 为核心计算的 CPU 用时，单位为秒。多项式系数可取有理数。

四、计时方法
------------

两种方法均使用 Maple 的 time() 计时。递归算法累加各层一元 Smith 型
计算、本原化、容度提取及重构的用时。行列式因子法统计子式计算、
最大公因子计算及不变因子恢复的用时。两者均不计入测试矩阵生成、
结果打印和独立验证的用时。

五、结果验证
------------

VerifyNecessaryConditions(F, d)
    检查 d 中各项的乘积是否与 det(F) 相伴，并检查相邻两项的整除关系。
    这两项是必要条件，单独通过这两项检查尚不足以确定 Smith 型。

VerifyAgainstDiagonal(d, diagEntries)
    对于 F = U.D.V，由于 U 和 V 为幺模矩阵，F 与 D 具有相同的不变因子。
    程序调用 DiagonalInvariantFactors(diagEntries) 计算 D 的不变因子，
    再与 d 逐项比较，检查对应项是否相差一个非零常数因子。

RunSmithTest(name, F, vars, diagEntries)
    调用 Algorithm2 并执行上述两项验证，打印计算结果、用时和验证结果。
