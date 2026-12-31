# McEliece 完整流程：密钥生成、加密、解密与 Stern 攻击

本文档把本仓库的代码从头到尾走一遍：密钥生成 → 加密 → Patterson 解密 →
Stern 信息集解码攻击，并说明每一步的数学原理、对应代码文件、参数选择和
实际运行结果。

背景：本仓库源自 2022–2023 年 Université Paris-Saclay 应用代数硕士的
McEliece 小组项目（报告见 `reports/`）。原始代码只完成了加密部分；
不可约测试、GMP 位集矩阵、Stern 攻击和 Patterson 解密是 2027-01-01
补齐的，代码注释和 README 中均有标注。

## 0. 参数与记号

二元 Goppa 码由三样东西定义：

- 扩域 $\mathbb{F}_{2^m}$，用本原多项式和 log/exp 表实现（`corps.c`）；
- Goppa 多项式 $g(x)$，次数 $t$，系数在 $\mathbb{F}_{2^m}$ 中且在该域上不可约；
- $n$ 个互不相同的定位子 $l_1,\dots,l_n \in \mathbb{F}_{2^m}$，满足 $g(l_i)\ne 0$。

码长 $n$，维数 $k \ge n-mt$，最小距离 $d \ge 2t+1$，可纠 $t$ 个错误。
校验矩阵为 $mt \times n$ 二元矩阵，第 $(i,s)$ 行第 $j$ 列是
$l_j^{\,i}/g(l_j)$ 的第 $s$ 个比特（$0\le i<t$，$0\le s<m$）。

本文用到的三组参数（均取 $\gcd(m,t)=1$，使二元本原多项式在
$\mathbb{F}_{2^m}$ 上仍不可约，可直接用作 $g$）：

| $m$ | $t$ | $n$ | $k=n-mt$ | $g(x)$ |
|---|---|---|---|---|
| 6 | 5 | 50 | 20 | $x^5+x^2+1$ |
| 8 | 9 | 150 | 78 | 9 次本原多项式 `0x211` |
| 10 | 11 | 300 | 190 | 11 次本原多项式 `0x805` |

$g$ 的不可约性可用仓库里的 Rabin 测试验证（`polynome.c` 基本版，
次数 ≤ 31；`polynome_gmp.c` GMP 版，任意次数）。

## 1. 密钥生成

1. 随机选定位子，构造校验矩阵 $H$（`patterson.c: goppa_matrice_controle`）。
2. 求 $H$ 的核的一组基，得到生成矩阵 $G$（$k\times n$）。
   代码中用高斯消元求零空间（`stern.c: matrice_controle`，对 $H$ 用一次
   即得 $G$）。
3. 随机生成可逆二元矩阵 $S$（$k\times k$）和置换矩阵 $P$（$n\times n$）
   （`cle.c: matrice_alea_inv / matrice_permutation`：从置换矩阵出发做
   随机行异或，保证可逆）。
4. 公钥 $\widetilde{G} = SGP$ 与纠错能力 $t$；私钥 $(S, G, P)$ 以及
   Goppa 结构 $(g, l_1,\dots,l_n)$。

安全直觉：$\widetilde{G}$ 看起来像随机线性码的生成矩阵，Goppa 结构被
$S$（换基）和 $P$（置换坐标）隐藏。攻击者面对的是一般线性码的译码问题
（NP 完全），合法接收者则能用 Goppa 结构快速纠错。

> 历史注记：原始代码的 `H_prime` 把校验矩阵元素写成了 $l_i^j \cdot g(l_i)$
> 而非 $l_i^j/g(l_i)$，且 `valeur_pol` 中零系数实际按 1 处理，因此原始
> $\widetilde{G}$ 只是一个普通线性码——加密和攻击仍成立，但没有可供
> Patterson 解密的 Goppa 结构。`patterson.c` 按正确构造独立实现。

## 2. 加密

明文 $m\in\mathbb{F}_2^k$，随机选重量恰为 $t$ 的错误向量
$e\in\mathbb{F}_2^n$（`chiffrement.c: erreur`），密文

$$y = m\widetilde{G} \oplus e.$$

代码：`chiffrement.c: chiffrement`。矩阵乘法可用基本版
（`matrice.c`，逐比特）或 GMP 位集版（`matrice_gmp.c`，每行一个
`mpz_t`，乘法化为逐行异或；$136\times400$ 乘 $400\times400$ 约 0.001 秒）。

## 3. 解密（Patterson 算法）

收到 $y$ 后：

1. 去置换：$yP^{-1} = mSG \oplus eP^{-1}$。$e' = eP^{-1}$ 仍是重量 $t$
   的错误，$mSG$ 是 Goppa 码字。
2. Patterson 纠错（`patterson.c: patterson_decode`）：
   - 伴随式 $s(x) = \sum_i r_i/(x-l_i) \bmod g$，其中 $r = yP^{-1}$；
     实现上用 $\frac{1}{x-l_i} \equiv \frac{(g(x)-g(l_i))/(x-l_i)}{g(l_i)}
     \pmod g$ 逐项累加。
   - 若 $s=0$，无错误。
   - 计算 $T(x) = \sqrt{s(x)^{-1} + x} \bmod g$。原理：错误定位多项式
     $\sigma(x)=\prod_{i\in\mathrm{supp}(e')}(x-l_i)$ 满足
     $s = \sigma'/\sigma$；写 $\sigma = a^2 + x b^2$（偶/奇部分），则
     $\sigma' = b^2$，于是 $s^{-1} = (a/b)^2 + x$。模 $g$ 开方利用特征 2
     下平方的 $\mathbb{F}_2$-线性性，解一个 $tm$ 维二元线性系统。
   - 对 $(g, T)$ 做扩展欧几里得算法，停在余式次数 $\le t/2$ 处，
     得 $a$（余式）与 $b$（余因子），满足 $a \equiv bT \pmod g$。
   - $\sigma = a^2 + x b^2$；$\sigma(l_i)=0$ 的位置即错误位置。
   - 校验：$r\oplus e'$ 的伴随式应为零，否则宣告失败。
3. $c = yP^{-1} \oplus e' = mSG$；解线性方程组得 $mS$，再解一次得 $m$。

复杂度以 $O(t^2)$ 量级的域运算为主，实际为毫秒级（见第 5 节）。

## 4. 攻击（Stern 信息集解码）

攻击者只有公钥 $(\widetilde{G}, t)$ 和密文 $y$。

归约（报告 3.3 节）：$e = y \oplus m\widetilde{G} \in \{y,0\} + C$，
即 $e$ 是增广码 $\{y,0\}+C$ 中重量为 $t$ 的码字。求增广码生成矩阵
（$\widetilde{G}$ 的行加上 $y$）的校验矩阵 $H'$（$(n-k-1)\times n$），
问题化为：在 $\ker H'$ 中找重量 $t$ 的向量。

Stern 算法每轮（`stern.c: stern_attaque`，参数 $p=2$，$l$ 约 10–12）：

1. 随机置换列，对 $H'$ 做高斯消元，得到 $n-k-1$ 个主元列（主元列构成
   单位阵），其余 $k+1$ 列为信息集。
2. 信息集列随机二分到 $X$、$Y$。
3. 随机选 $l$ 个行指标 $J$。
4. 枚举 $X$、$Y$ 中所有 $p$ 元子集 $A$、$B$，计算投影
   $\pi(A) = \sum_{j\in A} \Gamma^j|_J$（$\Gamma$ 为消元后的矩阵），
   排序找碰撞 $\pi(A)=\pi(B)$。
5. 对碰撞对算 $V = \sum_{j\in A\cup B}\Gamma^j$；若 $\mathrm{wt}(V)=t-2p$，
   则 $e$ 在 $A\cup B$ 处为 1、在 $V$ 的支撑对应的主元列处为 1，
   其余为 0。否则进入下一轮。

每轮成功概率约为
$\binom{k/2}{p}^2 \binom{n-k-l}{t-2p} / \binom{n}{t}$。
恢复 $e$ 后 $c = y\oplus e$，解 $m\widetilde{G}=c$ 得明文。

注：原项目组员实现了五步但未得到结果；按上式小参数下几百轮即应成功，
失败应为实现细节（随机主元消元、增广码维数等）而非参数问题。

## 5. 运行与实测结果

```sh
make                # 基本版加密测试（无需 GMP）
make test_gmp       # GMP 版 Rabin + 位集矩阵（需 libgmp-dev）
make test_stern     # Stern 攻击端到端
make test_patterson # 完整往返：生成/加密/Patterson 解密
```

实测（2027-01-01，本机）：

```
# test_patterson：完整往返
m=6 t=5 n=50 k=20 : dechiffrement OK (poids erreur 5, 0.000 s)
m=8 t=9 n=150 k=78 : dechiffrement OK (poids erreur 9, 0.001 s)
m=10 t=11 n=300 k=190 : dechiffrement OK (poids erreur 11, 0.003 s)

# test_stern：攻击原始加密参数（n,m,t)，恢复错误与明文
n=50 m=6 t=8 k=10 l=10 : erreur recuperee, message recupere, 151 iterations, 0.01 s
n=150 m=8 t=10 k=80 l=12 : erreur recuperee, message recupere, 58 iterations, 0.04 s
n=300 m=10 t=20 k=120 l=12 : erreur recuperee, message recupere, 1389 iterations, 2.88 s
```

解密毫秒级、攻击在这些玩具参数下秒级——这正是 McEliece 的设计点：
合法解密便宜，一般译码昂贵。真实参数（如 Classic McEliece 的
$n=3488, t=64$）下 Stern 类攻击复杂度在 $2^{128}$ 量级以上，
代价是公钥有数百 KB。

## 6. 代码地图

| 文件 | 内容 |
|---|---|
| `corps.c/.h` | $\mathbb{F}_{2^m}$：本原多项式、log/exp 表 |
| `goppa.c/.h` | 原始 Goppa 多项式/定位子生成与求值 |
| `cle.c/.h` | 原始密钥生成（$S$、$P$、$\widetilde{G}$） |
| `chiffrement.c/.h` | 错误向量生成与加密 |
| `matrice.c/.h` | 基本版二元矩阵（逐比特） |
| `matrice_gmp.c/.h` | GMP 位集行矩阵（2027 新增） |
| `polynome.c/.h` | Rabin 不可约测试基本版（2027 补完） |
| `polynome_gmp.c/.h` | Rabin 测试 GMP 版，任意次数（2027 新增） |
| `stern.c/.h` | Stern 信息集解码攻击（2027 新增） |
| `patterson.c/.h` | 正确 Goppa 构造 + Patterson 解密（2027 新增） |
| `test_*.c` | 各部分测试，见 Makefile |

已知短板：随机数仍为 `srand(time(NULL))` + `rand()`（非密码学安全）；
Stern 的 $p$ 只实现了 2；基本版矩阵逐比特存储，大参数请用 GMP 版。
