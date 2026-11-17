# 单粒子与双电子发生器参考合同

本文件明确 [PLAN §5](../PLAN.md) 的已接受定义，不是发生器实现或 S3 验收结果。
来源身份见 [sources.json](sources.json)，数值见
[reference_values.json](../config/reference_values.json)。

## 1. 单粒子

阴极中心气体侧 `z_c+epsilon`，`mu=cos(theta_z)~U(0,1)`，
`phi~U(0,2*pi)`，方向 `(sqrt(1-mu²)cos(phi),sqrt(1-mu²)sin(phi),mu)`。
不均匀抽 theta，不使用 Lambert 加权或隐藏掠角截断。
两装置均同此定义；源层、窗口、多条 alpha 线不在此理想点源模型内。

## 2. 轻 Majorana 领先阶近似

```text
T2 = Q - T1; 0 <= T1 <= Q
Ei = Ti + me; pi = sqrt(Ti*(Ti+2*me)); beta_i = pi/Ei
g(T1) = p1*E1*p2*E2*FC(Zd,E1)*FC(Zd,E2)
p(T1,u) proportional to g(T1)*(1-beta1*beta2*u), -1 <= u=cos(theta12) <= 1
p(u | T1) = (1-beta1*beta2*u)/2
```

能量/动量采用同一 me*c² 单位及 c=1。`ali-0706.4165v4` §2.3 Eq.43
给出相空间，Eq.45/48/53/59–60 给出此电子波函数近似下的库仑/角度项。
不将完整论文含核反冲、P 波等修正后的总积分 K 表当作每事件常数 beta1*beta2，
也不声称本简化式等同其完整核模型。此处忽略核反冲、辐射、屏蔽和更高阶修正。

Fermi 函数明确采用同文 Eq.53：

```text
gamma = sqrt(1-(alpha*Zd)^2); y = alpha*Zd*E/p
F0 = 4/Gamma(2*gamma+1)^2 * (2*p*R)^(2*(gamma-1))
     * exp(pi*y) * |Gamma(gamma+i*y)|^2
```

R 在自然单位中是核半径。对同一核素的**归一化形状**，R 与前因子仅为
能量无关常数，可用 `p_hat=p/me` 写
`FC_shape=p_hat^(2*(gamma-1))*exp(pi*y)*|Gamma(gamma+i*y)|²`，
省去常数后归一化；不需猜填核半径，也不能由此计算绝对衰变率。
S3 应以 log-Gamma/端点极限稳定求值，不能在 p→0 时溢出、置零或偷偷截去软电子。
该 FC 与气体 Fano F 完全不同。

## 3. Q 与核电荷

- Xe136→Ba136：Zd=56；Redshaw 等 PRL 98,053003 (2007)，
  DOI `10.1103/PhysRevLett.98.053003`，所读 OSTI 摘要给 Q=2457.83(37) keV。
- Se82→Kr82：Zd=36；Lincoln 等 PRL 110,012501 (2013)，
  DOI `10.1103/PhysRevLett.110.012501`、arXiv:1211.5659v1，Q=2997.9(3) keV。
- 保留 PLAN 矩阵的名义 Q=2457.8/2997.9 keV（2.4578/2.9979 MeV）。
  第一个与参考中心差 0.03 keV 是显式舍入，不静默改变研究矩阵；
  Q 的参考不确定度不是逐事件能量展宽，不逐事件随机抖动 Q。
- 气体组成与 Q 核素独立；Se 能标不等于 SeF6 性能研究。

## 4. 整候选联合朝内条件化（固定）

每次重抽完整 `(T1,u,整体取向)`。第一方向全 4π 均匀；
第二方向相对第一方向固定夹角 theta12、相对方位均匀。
只有 `d1_z>0 && d2_z>0` 接受，才送入 Geant4。
拒绝后不保留 T1/u 只反复旋转，不分别重抽/反射，不固定角平分线 +Z。

独立验收几何式（固定两电子夹角 theta）：

```text
A(theta) = (pi-theta)/(2*pi), 0 <= theta <= pi
A(0)=1/2; A(pi/2)=1/4; A(pi)=0
p_in(T,u) proportional to g(T)*(1-beta1*beta2*u)*A(arccos(u))
A(T) = integral_{-1}^1 [(1-beta1*beta2*u)/2]*A(arccos(u)) du
     = 1/4 - beta1*beta2/16
```

第一式由两半球交叠球面面积 `2*(pi-theta)` 除以 `4*pi` 得到，
不是拟合参数；最后一式是同一接受函数的直接积分，可供 S3 独立对照。
因 A(T) 非常数，能量分配亦被条件化改变；每条电子的边缘方向不再严格半球均匀。
保存全部候选的计数、能量/夹角/方向及接受标记，接受事件关联 candidate_id；
分别输出条件化前后的分布和接受率。不把此阴极模型接受率称全体积 bb 接受度。

## Key insight

条件化必须施加于整个原始联合分布；“两条都朝内”不是对固定一对电子反复找朝向。
