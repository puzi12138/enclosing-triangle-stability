# 用旋转三角形恢复凸体的稳定性

[English](README.md) · 简体中文

**已证明 · Proved。** 固定一个等腰三角形。在每个转角，量取三角形经平移后恰能包住未知凸体所需的最小缩放倍数。若两组数据在所有转角的差都不超过 $`\varepsilon`$，两凸体经最佳平移对齐后仍可能相距多远？当三角形的法向角满足有界部分商条件时，这一最坏距离的锐阶是 $`\varepsilon^{2/3}`$。对任意无理角，连分数的两个相邻收敛分母给出每个误差尺度上的双边估计。

## 定理

设 $`B`$ 是平面闭单位圆盘，$`R_t`$ 表示转角 $`t`$ 的旋转。固定面积为 $`A`$、腰长为 $`\ell`$ 的非退化等腰三角形 $`T`$，三条边的外法向角为 $`-\theta,\theta,\pi`$，其中 $`0<\theta<\pi/2`$。对非空紧凸集 $`K,L\subset B`$ 定义

```math
\lambda_K(t)=\inf\{s\ge 0:\ K\subset x+sR_tT\ \text{对某个 }x\in\mathbb R^2\},\qquad
d_{\mathrm{tr}}(K,L)=\inf_{v\in\mathbb R^2}d_H(K,L+v).
```

令 $`\omega_T(\varepsilon)`$ 为所有满足 $`\lVert\lambda_K-\lambda_L\rVert_\infty\le\varepsilon`$ 的上述凸集对的 $`d_{\mathrm{tr}}(K,L)`$ 上确界。写 $`X\asymp_T Y`$ 表示 $`X/Y`$ 上下均有只依赖 $`T`$ 的正常数界。

**有界部分商情形。** 若 $`\theta/\pi`$ 是部分商有界的无理数，则对每个充分小的 $`\varepsilon>0`$，

```math
\omega_T(\varepsilon)\asymp_T \varepsilon^{2/3}.
```

上界允许凸体任意薄，包括线段和单点。每个误差尺度的下界都能用两个光滑严格凸体实现到常数因子。它们都含有 $`\tfrac38 B`$，曲率半径都在 $`[3/8,5/8]`$ 中。

**一般无理角。** 设 $`\theta/\pi`$ 无理，令

```math
\beta=\pi-\theta,\qquad \alpha=\frac{\beta}{2\pi},\qquad
\eta=\frac A\ell\,\varepsilon.
```

以 $`q_j`$ 表示 $`\alpha`$ 的简单连分数收敛分母。对每个充分小的 $`\varepsilon>0`$，取唯一满足 $`q_j\le\eta^{-1/3}<q_{j+1}`$ 的 $`j`$，则

```math
\boxed{\displaystyle
\omega_T(\varepsilon)\asymp_T
\min\{q_j^{-2},\,\eta q_{j+1}\}.}
```

这里的两侧常数均与 $`j`$ 无关。以下先证一般公式，再由它导出有界部分商情形及其他 Hölder 指数的充要条件。

## 三条边如何决定最小外接尺度

记 $`u(t)=(\cos t,\sin t)`$，$`h_K(t)=\max_{y\in K}y\cdot u(t)`$。设 $`T`$ 的外单位法向为 $`u_i`$，对应的边长为 $`\ell_i`$，支撑数为 $`b_i=\max_{y\in T}y\cdot u_i`$。将有向边向量各旋转同一个直角，利用三条边首尾闭合，得到 $`\sum_i\ell_i u_i=0`$。取三角形内部一点为原点，以它和三条边分割面积，得到 $`\sum_i\ell_i b_i=2A`$。第一式保证换回原点时第二式仍成立。底边长因此为 $`2\ell\cos\theta`$。

对给定的 $`t`$，置 $`v_i=R_tu_i`$，并记 $`h_K(v_i)=\max_{y\in K}y\cdot v_i`$。包含关系 $`K\subset x+sR_tT`$ 等价于 $`h_K(v_i)\le x\cdot v_i+sb_i`$ 对三条边同时成立。将它们分别乘以 $`\ell_i`$ 后相加，得到

```math
s\ge s_*=\frac{\sum_i\ell_i h_K(v_i)}{2A}.
```

对任意 $`y\in K`$ 都有 $`h_K(v_i)\ge y\cdot v_i`$，所以 $`s_*\ge0`$。取 $`s=s_*`$ 时，向量 $`(h_K(v_i)-s_*b_i)_i`$ 与 $`(\ell_i)_i`$ 正交。由于三条法向张成平面，映射 $`x\mapsto (x\cdot v_i)_i`$ 的像是二维的，恰好等于这个正交平面。选取对应的 $`x`$，三条支撑不等式就同时取等。故

```math
\lambda_K(t)=\frac{\ell}{2A}
\bigl[h_K(t-\theta)+h_K(t+\theta)+2\cos\theta\,h_K(t+\pi)\bigr].
```

若按 $`|P+sQ|=|P|+2sV(P,Q)+s^2|Q|`$ 定义混合面积，则三角形的边长测度在 $`v_i`$ 处的质量为 $`\ell_i`$。混合面积的积分公式于是给出 $`\lambda_K(t)=V(K,R_tT)/A`$。[Rataj，混合面积公式 (1)](https://www.ias-iss.org/acta/ActaStereologica_pdf/AS_450.pdf#page=1)

将转角平移 $`\pi`$，引入圆周上的线性算子

```math
Dg(t)=\tfrac12\bigl[g(t+\beta)+g(t-\beta)\bigr]-\cos\beta\,g(t),
\qquad \lambda_K(t+\pi)=\frac{\ell}{A}Dh_K(t).
```

$`D`$ 在 $`e^{int}`$ 上的乘子是 $`m(n\beta)`$，其中 $`m(s)=\cos s-\cos\beta`$。它在相位圆周上恰有 $`\pm\beta`$ 两个简单零点。由于 $`\alpha`$ 无理，整数频率中乘子为零的恰是 $`n=\pm1`$。这两个频率的实线性空间由平移项 $`p_v(t)=v\cdot u(t)`$ 构成。设 $`f`$ 是从 $`h_K-h_L`$ 减去其一次谐波所得的函数。由支撑函数的 Hausdorff 距离公式，

```math
d_{\mathrm{tr}}(K,L)\le\lVert f\rVert_\infty,\qquad
\widehat f(1)=\widehat f(-1)=0,\qquad \lVert Df\rVert_\infty\le\eta.
```

这里对齐所选的平移给出一个上界。若数据完全相等，由其余各阶的乘子均非零便知 $`f=0`$，从而两凸集互为平移。

## 每个收敛分母给出的上界

**凸性控制傅里叶系数。** 取归一化 $`\widehat h(n)=(2\pi)^{-1}\int_0^{2\pi}h(t)e^{-int}\,dt`$。令 $`\mu_K=h_K''+h_K`$，导数取分布意义。对方向 $`t`$ 的一个支撑点，同时考察 $`t+s`$ 和 $`t-s`$ 两个方向，就有 $`h_K(t+s)+h_K(t-s)\ge2\cos(s)h_K(t)`$。两边对非负光滑试验函数积分，移项后除以 $`s^2`$ 并令 $`s\to0`$，得 $`\mu_K`$ 为正测度。它的总质量是 $`\int_0^{2\pi}h_K(t)\,dt\le 2\pi`$，因为 $`K\subset B`$。又有

```math
(1-n^2)\widehat h_K(n)=\frac1{2\pi}\int e^{-int}\,d\mu_K(t).
```

对两个集合相减，并计入已去掉的一次谐波，得到 $`|\widehat f(n)|\le 4/(1+n^2)`$。这个统一界只用到外半径。

**小乘子的频率间距。** 记 $`\lVert x\rVert_{\mathbb Z}`$ 为到最近整数的距离。设 $`p_k/q_k`$ 为 $`\alpha`$ 的第 $`k`$ 个收敛分数。连分数的估计及第二类最佳逼近性质给出

```math
\frac1{q_{k+1}+q_k}\lt \lVert q_k\alpha\rVert_{\mathbb Z}\lt \frac1{q_{k+1}},\qquad
\lVert r\alpha\rVert_{\mathbb Z}\ge\lVert q_{k-1}\alpha\rVert_{\mathbb Z}
\quad(0\lt |r|\lt q_k).
```

第一式来自将下一项完整商代入连分数公式。第二式也可由相邻收敛分数的行列式为 $`\pm1`$ 看出。取 $`0<r<q_k`$，把 $`(r,p)`$ 写成 $`(q_{k-1},p_{k-1})`$ 与 $`(q_k,p_k)`$ 的整数线性组合。第一个系数非零，两个系数若均非零则异号。由于相邻收敛分数的误差异号，两项对 $`r\alpha-p`$ 的贡献同号，绝对值至少为 $`|q_{k-1}\alpha-p_{k-1}|`$。对整数 $`p`$ 取最小值即得结论。这里只需充分大的 $`k`$。

固定一个充分大的 $`q=q_k`$，取 $`\delta=\pi/(16q)`$，在 $`\beta`$ 和 $`-\beta`$ 两侧分别取半径 $`2\delta`$ 的圆弧。若 $`n\beta`$ 落入 $`\sigma\beta`$ 附近的这条弧，其中 $`\sigma=\pm1`$，且 $`n\ne\sigma`$，则 $`\lVert(n-\sigma)\alpha\rVert_{\mathbb Z}\le\delta/\pi`$。若 $`n,n'`$ 的相位同在这条弧中，则 $`\lVert(n-n')\alpha\rVert_{\mathbb Z}\le 2\delta/\pi`$。而当 $`0<|r|<q`$ 时，上述最佳逼近界给出 $`\lVert r\alpha\rVert_{\mathbb Z}>1/(2q)`$。所以除去两个平移频率，同弧第一项有 $`|n|\ge q-1`$，其余不同频率两两相隔至少 $`q`$。在每条弧中分别对正整数和负整数按绝对值排序，第 $`j`$ 项的绝对值至少为 $`jq-1`$。写 $`d(s)`$ 为 $`s`$ 到 $`\{\beta,-\beta\}`$ 的模 $`2\pi`$ 弧距，便有

```math
\sum_{d(n\beta)\le 2\delta}|\widehat f(n)|
\le C\sum_{j\ge1}(jq-1)^{-2}\le Cq^{-2}.
```

**其余频率上的一致反演。** 取光滑的周期函数 $`0\le\chi\le1`$，在 $`d\le\delta`$ 上等于 $`1`$，在 $`d\ge2\delta`$ 上等于 $`0`$，并令 $`|\chi'|\le C/\delta`$。在两个零点附近将 $`g=(1-\chi)/m`$ 延拓为零。由于零点简单，$`|m|\ge c_T d`$。在 $`d\ge\delta`$ 上有 $`|g|\le C_T/d`$ 及 $`|g'|\le C_T/d^2`$。对这些界的平方积分，得到 $`\lVert g\rVert_2\le C_T\delta^{-1/2}`$ 和 $`\lVert g'\rVert_2\le C_T\delta^{-3/2}`$。取 $`N=\lceil\delta^{-1}\rceil`$。低频用柯西不等式，高频用 $`\sum_{|k|>N}k^{-2}\le2/N`$ 及 Parseval 等式，合计得到

```math
\sum_{k\in\mathbb Z}|\widehat g(k)|
\le C\bigl(N^{1/2}\lVert g\rVert_2+N^{-1/2}\lVert g'\rVert_2\bigr)
\le C_T/\delta.
```

于是 $`H(t)=\sum_k\widehat g(k)\,Df(t+k\beta)`$ 一致绝对收敛，且 $`\lVert H\rVert_\infty\le C_T\eta/\delta`$。它的第 $`n`$ 个傅里叶系数是 $`g(n\beta)m(n\beta)\widehat f(n)`$。因此 $`f-H`$ 的系数为 $`\chi(n\beta)\widehat f(n)`$，它们的绝对值之和由前一步估计。对每个充分大的收敛分母都得到

```math
d_{\mathrm{tr}}(K,L)\le\lVert f\rVert_\infty
\le C_T\bigl(\eta q_k+q_k^{-2}\bigr).
```

当 $`q_j\le\eta^{-1/3}<q_{j+1}`$ 时，在 $`q_j`$ 处使用这个估计得 $`2C_Tq_j^{-2}`$，在 $`q_{j+1}`$ 处使用则得 $`2C_T\eta q_{j+1}`$。两者取小即为一般公式的上界。

## 匹配的严格凸例

对任意充分大的 $`q_j`$ 取 $`n=q_j+1`$。余弦函数的 Lipschitz 界及收敛分数误差给出

```math
|m(n\beta)|=|\cos(\beta+q_j\beta)-\cos\beta|
\le 2\pi\lVert q_j\alpha\rVert_{\mathbb Z}<\frac{2\pi}{q_{j+1}}.
```

取 $`K=\tfrac12 B`$，并令 $`h_L(t)=1/2+b\cos(nt)`$，其中

```math
b=\min\left\{\frac1{8n^2},\frac{\eta q_{j+1}}{2\pi}\right\}.
```

有 $`3/8\le h_L+h_L''\le5/8`$。为验证这样的 $`h=h_L`$ 确为支撑函数，令 $`x(t)=h(t)u(t)+h'(t)u'(t)`$。曲线的导数为 $`(h+h'')u'(t)`$。固定 $`s`$ 时，$`x(t)\cdot u(s)`$ 的导数等于 $`(h+h'')(t)\sin(s-t)`$，故在 $`t=s`$ 取得唯一最大值 $`h(s)`$。曲线的凸包即所求严格凸体，其边界光滑，曲率半径为 $`h+h''`$。支撑数之界给出 $`\tfrac38 B\subset L\subset\tfrac58 B`$。这对凸体的数据差为 $`(\ell/A)b|m(n\beta)|\le\varepsilon`$。

在 $`n`$ 个等分方向 $`t_k=2\pi k/n`$ 上，$`\cos(nt_k)=1`$，而任一平移项 $`v\cdot u(t_k)`$ 的平均值为零。因此 $`b\cos(nt)-v\cdot u(t)`$ 的一致范数至少为 $`b`$。零平移取到这个值，故 $`d_{\mathrm{tr}}(K,L)=b`$。由 $`n=q_j+1\le2q_j`$，可得

```math
d_{\mathrm{tr}}(K,L)\ge c\min\{q_j^{-2},\,\eta q_{j+1}\}.
```

这一下界在给定的 $`\varepsilon`$ 上就成立。与上一节选取同一个 $`j`$，即证一般公式。

## 有界部分商与 Hölder 指数

若 $`a=\theta/\pi`$ 的部分商有界，则存在 $`\kappa_a>0`$ 使 $`k\lVert ka\rVert_{\mathbb Z}\ge\kappa_a`$ 对所有 $`k\ge1`$ 成立。这由上述最佳逼近性质及有界的相邻分母比得到。由于 $`2\alpha=1-a`$ 且 $`\lVert2x\rVert_{\mathbb Z}\le2\lVert x\rVert_{\mathbb Z}`$，也有 $`k\lVert k\alpha\rVert_{\mathbb Z}\ge\kappa_a/2`$。再由 $`\lVert q_j\alpha\rVert_{\mathbb Z}<1/q_{j+1}`$，相邻分母比 $`q_{j+1}/q_j`$ 有界。因此 $`q_j,q_{j+1}`$ 均与 $`\eta^{-1/3}`$ 同阶，一般公式的两项均与 $`\eta^{2/3}`$ 同阶。因 $`A/\ell`$ 固定，得到原题的 $`\varepsilon^{2/3}`$。

对任意无理 $`\alpha`$ 和 $`0<\gamma\le2/3`$，设 $`\tau=2/\gamma-2`$。存在常数使 $`\omega_T(\varepsilon)=O(\varepsilon^\gamma)`$ 当且仅当

```math
\sup_j\frac{q_{j+1}}{q_j^\tau}<\infty,
\qquad\text{等价于}\qquad
\inf_{r\ge1}r^\tau\lVert r\alpha\rVert_{\mathbb Z}>0
\quad(r\in\mathbb N).
```

充分性由 $`\min(X,Y)\le X^{1-\gamma}Y^\gamma`$ 直接得到。取 $`X=q_j^{-2}`$、$`Y=\eta q_{j+1}`$，利用 $`\tau\gamma=2(1-\gamma)`$ 消去 $`q_j`$ 的幂。反过来，在 $`\eta_j=(q_j^2q_{j+1})^{-1}`$ 处，上述两项相等。一般公式给出 $`q_j^{-2}\le C_T\eta_j^\gamma`$，整理即得分母增长条件。最后，对 $`q_j\le r<q_{j+1}`$ 用最佳逼近下界 $`\lVert r\alpha\rVert_{\mathbb Z}\ge\lVert q_j\alpha\rVert_{\mathbb Z}>1/(2q_{j+1})`$，再在 $`r=q_j`$ 处用相反方向的估计，就得到两个算术条件的等价性。

特别地，$`2/3`$ 指数成立恰好等价于 $`\alpha`$ 的部分商有界。这与 $`\theta/\pi`$ 的部分商有界也等价，反向传递只需在 $`\lVert k\alpha\rVert_{\mathbb Z}\ge c/k`$ 中以 $`2k`$ 代 $`k`$。对每个无理角，一般公式中两个量均至少为 $`\eta^{2/3}`$，在 $`\eta=q_j^{-3}`$ 处则有 $`\omega_T(\varepsilon)\asymp_T q_j^{-2}=\eta^{2/3}`$。故任何 $`\gamma>2/3`$ 都不能给出统一小误差上界。对较小指数，分母增长条件直接判定端点是否达到。上述双边估计只确定到固定倍数，最优渐近常数仍待确定。

## 与已有结果的关系

Rataj 给出全部旋转混合面积确定边界长度方向测度的充要条件，即测试体支撑函数在 $`0,2,3,\ldots`$ 阶的傅里叶系数均非零，并列举两腰夹角为 $`\pi`$ 的无理倍数的等腰三角形。本题的两腰夹角是 $`\pi-2\theta`$。混合面积比例与平移频率的计算给出同一类测试三角形的定性唯一性。[Rataj，*Estimation of Oriented Normal Direction Distribution via Mixed Areas*，第 80 页，式 (4)、(5)](https://www.ias-iss.org/acta/ActaStereologica_pdf/AS_450.pdf#page=4)

Kiderlen 的定理 2 从非零乘子倒数的多项式增长推出 $`L^2`$ 稳定估计。本题取一次支撑函数幂。将凸体各自平移以消去一次谐波，所需平移的长度不超过 $`2|\widehat h_K(1)|\le2`$，所以代表元的外半径仍一致有界。对这一幂次，定理只需外半径上界。部分商有界时，对 $`n\ne\pm1`$，两个相位距离 $`\lVert(n\pm1)\alpha\rVert_{\mathbb Z}`$ 都至少为 $`c_T/(1+|n|)`$，由简单零点得 $`|m(n\beta)|^{-1}\le C_T(1+|n|)`$。取增长参数 $`1`$，定理 2 给出的 $`L^2`$ 指数为 $`3/5-\xi`$，其中 $`\xi>0`$ 可任意小。再用其式 (23) 在二维换算到 Hausdorff 距离，得到任意小于 $`2/5`$ 的正指数。本文的逐尺度上界还用到了小乘子频率的间距以及全部转角上的一致数据误差。[Kiderlen，*Stability Results for Convex Bodies in Geometric Tomography*，定理 2](https://pure.au.dk/ws/files/34828043/imf_thiele_2007_04.pdf#page=10) · [式 (23)](https://pure.au.dk/ws/files/34828043/imf_thiele_2007_04.pdf#page=20)

[数学研究目录](https://github.com/puzi12138/math-research/blob/main/README.zh-CN.md)
