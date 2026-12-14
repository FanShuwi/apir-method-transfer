# 从 APIR v6 抽取的整数恢复条件

版本见 [来源](SOURCES.md)。以下把隐私、特征和代价分开。所有内积先作为整数恒等式理解。下标 $p$ 指地址素数，数据的特征不预设。

## 1. 可搬走的部分

固定一次要求正确的执行、一个目标线性泛函 $t$ 和每支可以实际得到的整数行矩阵 $A_b$（行作用于同一列输入 $x$）。定义

$$
I_b(t)=\{a\in\mathbb Z: at\in\operatorname{row}_{\mathbb Z} A_b\}=d_b\mathbb Z,\qquad d_b\ge 0.
$$

这是 $t$ 在商群里的类的消去理想。若只允许每支先单独消项，再把结果按整数相加，充要条件为 $\gcd_b d_b=1$。实际构造只需给一组可达的互素倍数，无须求最小值。对有限个分支，等价于对每个素数至少有一支能在 $\mathbb Z_{(p)}$ 上恢复目标（清掉与 $p$ 互素的分母）。该条件比逐素域可解强。单行 $[4]$ 与目标 $[2]$ 在每个域可解，但在 $\mathbb Z/4$ 不可解。即使目标为坐标向量，取行 $(1,2),(0,4)$ 和目标 $(1,0)$ 也一样。

* 允许跨支联合消项时须堆叠矩阵重算理想。两支分别只有 $(1,1),(0,1)$，目标 $(1,0)$ 时各支理想均为零，联合却有解。
* 在给定非零含幺交换环 $R$ 上，给定标量倍数 $a_b x_i$ 的 $R$ 线性恢复条件为 $(a_b)_b R=R$。单个非零元未必可逆。在 $\mathbb Z/6$ 上 $2,3$ 都不是单位，但 $3-2=1$。通用整数证书只用加减，可作用于任意阿贝尔群。地址位、选择和随机源需要另行实现。
* 行数、行的可计算性和系数位长都要记账。Smith/Hermite 形可在显式矩阵上检验，不能保证压缩描述、局部生成或隐私。这个理想表述属于标准整数线性代数。

## 2. v6 如何便宜地造出这些行

取 $P=p^a,Q=q^b$，$p,q$ 为不同素数，$a,b\ge1$，$L=PQ-1$。用 $[m]$ 的不同 $L$ 元子集 $S_j$ 作标签，$m$ 最小满足 $\binom mL\ge N$。令 $T=|S_i\cap S_j|$。$\phi_d(S)$ 是包含于 $S$ 的 $d$ 子集的指示向量。以下描述 $p$ 支，另一支交换参数。

1. **减少需要插值的行数**（§3.1）。地址对 $r,r'=r+\lambda\phi_{P-1}(S_i)$ 在 $\mathbb F_p$ 上，$\lambda\ne0$。地址内积 $b_j$ 的差为 $\lambda\binom{T}{P-1}$。取 $(1+y)^T$ 的 $y^{P-1}$ 项得该二项式模 $p$ 等于 $[P\mid T+1]$。所以只须处理 $T_u=P(u+1)-1,\ 0\le u\le h=Q-1$。两支平行，每支自己消完所有非目标项。
2. **给目标一个单位差**（§§2.3, 3.3）。每端发 $Y_k(z)=\sum_j \epsilon_k(b_j(z))x_j V_j$，$\epsilon_k$ 为标准代表的第 $k$ 位，$V_j$ 拼接 $\phi_0,\ldots,\phi_h$。本地选目标变化的一位，乘其差 $\sigma=\pm1$。未变地址在相减时消失，目标获得 $\sigma^2=1$。直接把模三代表从 0 变 2 当标量差会在特征二丢目标。公开所选位可能泄露目标。
3. **控制分母的素因子**（§3.2）。$B_{ud}=\binom{T_u}d$，$0\le u,d\le h$。Vandermonde 只用来算行列式。实际消项由 $c=\operatorname{adj}(B)e_h$ 完成。

$$
\det B=\frac{\prod_{u<v}(T_v-T_u)}{\prod_{d=0}^h d!}
=P^{h(h+1)/2},\quad
g(T)=\sum_d c_d\binom Td,\quad g(T_u)=(\det B)[u=h].
$$

等距消掉所有额外的阶乘，公差是 $P$。运行时二项式来自 $\langle\phi_d(S_i),\phi_d(S_j)\rangle$ 的计数，无须除法。把各块乘 $c_d$ 拼成 $U_i$，则 $\sigma\langle U_i,Y_k(r')-Y_k(r)\rangle=D_p x_i$，其中 $D_p=\det B$。另一支给 $D_q=Q^{P(P-1)/2}$。扩展欧几里得算法预先求 $uD_p+vD_q=1$。全程不判断哪支变零。

4. **更小乘数**（附录 A）。$W(T)=\prod_{j=1}^h(T-(jP-1))$，$b=h!/p^{v_p(h!)}$。对任意整数 $T$ 和素数 $\ell\ne p$，每个模 $\ell^k$ 的完整周期贡献一个可整除因子，故 $W/b$ 整值，逐阶前向差分给整数二项式系数。目标值 $P^h p^{v_p(h!)}$。事实上它在此固定节点、次数至多 $h$ 的整数二项式模型中最小。任意可行非零多项式为有理倍数的 $W$，约分后分母整除所有 $W(T)$。取 $T=0$ 排除 $p$，取 $T=L$ 限制其余素因子到 $b$。这条最小性是直接推论。§2 的两支为 $32,81$，满足 $17\cdot81-43\cdot32=1$。§3 通式为 $64,729$。若两支直接用未除因子的乘积则是 $32,162$，会一起在特征二失效。

## 3. 代价与边界

写 $F_h=\sum_{d=0}^h\binom md$，$t_p=\binom m{P-1}$，$\ell_p=\lceil\log_2 p\rceil$。基本版每端每支上传 $\ell_p t_p$、下载 $\ell_p F_h$ 个原生元素。两支相加再乘二。朴素每端每支可用 $O(N\ell_p F_h)$ 次数据加法及 $N\ell_p$ 次按位门控，另计地址电路。固定 $4,3$ 得 $O(N^{3/11})$。取 $P,Q\asymp s$ 时 $\log C=O(s\log s+(\log N)/s)$，优化得 $O(\sqrt{\log N\log\log N})$。生成器用多项式位长的整数消元和加倍加法。固定查询时对数据线性，不能从这里推出查询次数低。

§4 用 $B=\lceil\log_2(p^{t_p})\rceil$ 个公平位，地址取槽号模 $p^{t_p}$。在每条目标线上按地址排列其一或两个副本，按最大块长旋转，保持槽置换并保证地址改变。两支种子独立。直接模约减再平移一般破坏边缘分布。§6 在 $101\le p=P<q=Q$ 时另用九色循环和 Hall 匹配，使两支三值权差均非零且至多一支绝对值为二，按边做 Bézout。下载每端降为 $F_{q-1}+F_{p-1}$，联合地址另可打包。这两项都是独立的协议工程，未进入整数理想判据。

## 4. 不重复计算的先例

* [ABL ePrint 2024/1599](https://eprint.iacr.org/2024/1599)，所读 2024-10-08 版 Protocol 4.3、Lemma 4.4、Theorem 4.6（v6 引用的节号不同）。地址差乘内积和选定回复特征已有。参见 [Dvir–Gopi](https://arxiv.org/abs/1407.6692)、[AIS 2026/1224](https://opencryptology.org/2026/1224) 的模型背景。
* [Hexagon v1](https://hexagonmath.org/pdf/2612.01306v1) 第 2–3 页及 §§10–11，记 $a\asymp\log\log N$。定理 1 的 $\log C=O(a^2)$ 允许除法、零检验及域随机性，分大特征矩与小特征 Frobenius 路径，错误至多 $2^{-N}$。定理 2 的 $\log C=O(a^2\log a)$ 逐种子零错，频率递归、分圆探针和整数表另造两支，保留互素恢复。§11 也已用其他特征满秩控制整数表的分母。因此把“避开坏素数”本身抽象出来不足以成为新结果。位模型另见 [Ragavan v2](https://hexagonmath.org/2612.01006v2) 和 [BPP](https://arxiv.org/abs/2612.15483)。
* 公开研究仓已有 [逐边单位](https://github.com/FanShuwi/arithmetic-pir-research/blob/0e010e15228b40395ef6bf7adf7c9bebb76516ed/checkpoints/apir-unit-round/RESULT.md)、[混合张量及交换环模论部分](https://github.com/FanShuwi/arithmetic-pir-research/blob/0e010e15228b40395ef6bf7adf7c9bebb76516ed/checkpoints/apir-pair-round/tensor/RESULT.md)、[跨特征限制](https://github.com/FanShuwi/arithmetic-pir-research/blob/0e010e15228b40395ef6bf7adf7c9bebb76516ed/checkpoints/apir-cross-field-lower-round/RESULT.md) 和 [布尔乘积显式表障碍](https://github.com/FanShuwi/arithmetic-pir-research/blob/0e010e15228b40395ef6bf7adf7c9bebb76516ed/checkpoints/pir-tensor-transfer-round/FIBRES.md)。固定查询的整数恒等式经基变换仍成立，已有的张量或布尔表结论也有自己的假设。以上均不算新原语、一般环上的新下界或全模型的环化。
