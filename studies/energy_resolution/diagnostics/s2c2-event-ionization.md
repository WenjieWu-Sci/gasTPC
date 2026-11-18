# S2c-2：事件级总整数电离与条件 multinomial 分配

状态：实现及聚焦验证完成，待独立 Kimi 审阅；不代表 S2c-1 的 legacy 逐 step 诊断失效，
也不代表 NIEL、几何、输运或生产样本已验收。Magboltz 任务保持独立，未启动 12 点。

## 实现边界与生产接口

- `IonizationModel::ComputeEventElectrons(eion_eV, driftDistance_cm)` 返回每段
  `primary`、`surviving` 及总数。先按总 Eion 生成一次整数 N，再以
  `p_i=Eion_i/sum(Eion)` 条件 multinomial 分配；最后非零 attachment 时每段仅执行一次
  二项存活抽样。Ar/Xe attachment=0，故 surviving=primary。
- `SteppingAction` 不再调用电离模型，只记录沉积和 drift distance；`EventAction`
  在 `EndOfEventAction` 调用一次新 API 并回填每段 `TPCHit::nElectrons`。
  `TPCHit` 新增内部 `driftDistance_cm`，既有输出字段不变，primary/surviving 完整输出
  schema 留待 S2d。生产不再有逐 step 总 Fano 调用，后处理不再抽 Fano。
- 旧 `ComputeElectrons` 保留给 S2c-1 **legacy** 诊断及旧回归，不是生产入口。
- 本步仍读取现有 `GetTotalEnergyDeposit` 作为 NIEL 分离前的接口输入；这不是 Eprimary，
  也没有宣称完成 `Edep_total-NIEL`。S2d 必须替换/核验为明确的 Eion 字段。
  新统计测试直接传入明确 Eion 权重，不绕过该边界。
- 不改几何、密度、发生器、扩散/ENC、输运或 Magboltz，不运行 Geant4 事件。

## 总整数模型与适用域

正总 Eion 时使用当前高斯核一次：`round(mean+sqrt(F*mean)*Z)` 后 clamp 到非负。
它不是低均值通用精确保矩算法。为避免把近似暗中用于未验收区域，生产 API 对正总量要求：

```text
mean >= 1000
F*mean >= 100
mean >= 100*F       (即 mean/sigma >= 10)
```

不满足者明确抛出异常；零总 Eion/全零权重直接返回零且不抽随机数。
F=0 只在均值为精确整数时允许，非整数均值明确拒绝，不能伪装成无偏整数计数。
域内验收采用均值相对误差 `1e-6`、方差 `0.1%` 的模型容差，另加最多 6 个 MC 标准误；
这些容差来自 S2c-1 的离散化诊断，不表示严格等矩。域外不是静默回退，后续若需低能事件
必须另行选择并审阅离散模型。

给定总均值 `mu=Eion/W`、总方差 `F*mu`，固定 N 的条件下：

```text
sum_i n_i = N
E[n_i] = mu*p_i
Var(n_i) = mu*p_i + (F-1)*mu*p_i^2
Cov(n_i,n_j) = (F-1)*mu*p_i*p_j  (i != j)
```

实现用逐段条件二项分布，最后一个正权重段接收精确余数，零权重段不消耗随机数。
分配是固定总数相关模型，不把局部边际误称为独立 Fano 抽样。固定权重的合并段由
二项可加性保持同一分布；同一 fresh seed 的首次总 N 与分段数无关。连续运行时不同分段
消耗不同数量的分配随机数，因此只承诺相同分段/输入序列的 seed 重放及分布不变性，
不承诺跨分段逐事件 RNG 序列相同。

## 可复算命令与输出

在仓库根目录使用已有 GCC 13.3/C++17：

```bash
g++ -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude \
  tests/test_event_ionization.cc src/GasProperties.cc src/IonizationModel.cc \
  src/RandomSeeds.cc src/ConfigManager.cc -o "$RUN_DIR/test_event_ionization"
"$RUN_DIR/test_event_ionization" "$RUN_DIR/results"
```

本次原始输出目录为
`/home/wuwenjie/Data/gasTPC-energy-resolution/s2c2-event-ionization-GVx6r9/`。
测试耗时约 **2.17 s**，输出 **420086 项检查**；包含解析目标、MC 均值/方差/协方差、
标准误和 seed 的三份 CSV 及 metadata 已入 Git：

- `s2c2_event_moments.csv`：Ar/Xe 总量、Ar 非等权局部量及协方差。
- `s2c2_event_split_moments.csv`：Ar 相同总 Eion 的 1/2/4/16/64 等权分段。
- `s2c2_event_group_moments.csv`：固定权重合并对照。
- `s2c2_event_metadata.txt`：样本数、容差、编译器、算法身份。

每个统计案例使用 30000 事件；不提交逐事件原始大样本。既有 50+111 回归也通过，
既有 Geant4 工程以 parallel=2 编译链接成功，未运行事件。

## 代表性结果

### 总量与分段不变性

Ar 使用 W=26.4 eV、F=0.16，目标 mean=2000、Var=320；Xe 使用 W=22 eV、F=0.15。

| 案例 | MC 总均值 | 目标均值 | MC 总方差 | 目标方差 | 方差 z |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ar，三段非等权 | 2000.0056 | 2000 | 322.0472 | 320 | +0.781 |
| Xe，三段非等权 | 1999.9341 | 2000 | 297.9052 | 300 | −0.853 |
| Ar，1 段 | 1999.8686 | 2000 | 325.8073 | 320 | +2.205 |
| Ar，2 段 | 2000.0794 | 2000 | 314.4956 | 320 | −2.159 |
| Ar，4 段 | 1999.7693 | 2000 | 317.5268 | 320 | −0.942 |
| Ar，16 段 | 1999.9301 | 2000 | 323.0724 | 320 | +1.175 |
| Ar，64 段 | 1999.9392 | 2000 | 321.2673 | 320 | +0.486 |

不同分段没有再出现 S2c-1 的逐 step 取整漂移；每行完整均值/方差标准误见 CSV。
所有分段均严格满足总数守恒。这里的“相同”是统计分布和声明容差内的一致，不是每个
随机序列在跨分段时逐项相同。

### 非等权局部矩与协方差

Ar、`p=(0.2,0.3,0.5)`、mu=2000；目标局部方差分别为 332.8、448.8、580，
目标协方差分别为 −100.8、−168、−252。

| 量 | MC 均值 | MC 方差/协方差 | 目标二阶量 |
| --- | ---: | ---: | ---: |
| n0 | 400.0802 | 334.5635 | 332.8 |
| n1 | 599.9853 | 448.5989 | 448.8 |
| n2 | 999.9401 | 584.8679 | 580 |
| Cov(n0,n1) | — | −99.2477 | −100.8 |
| Cov(n0,n2) | — | −171.4957 | −168 |
| Cov(n1,n2) | — | −252.2482 | −252 |

这些结果同时验证局部均值、`mu*p_i+(F-1)*mu*p_i^2` 及负协方差，而非只检查总方差。
固定权重合并 `(0.2+0.3,0.5)` 与 `(0.5,0.5)` 的对照：均值分别 999.9398、1000.0036，
方差分别 581.4254、578.5937，目标均为均值 1000、方差 580；分布在 MC 误差内一致。

### 边界与 attachment

- 空事件、全零 Eion、零权重段、非等权段、负值/NaN/Inf、漂移负值及维度不匹配均有检查。
- F=0 的整数均值可守恒分配；非整数均值和低正均值高斯域明确拒绝。
- 同 seed 重建序列一致，不同 seed 有序列差异，私有电离流与无关 RNG 隔离。
- SF6 对照在分配后按段执行一次 attachment：零漂移段保留 primary，超长漂移段 surviving=0，
  总数按 surviving 重算，未静默重复衰减。

## 后续 gate

本步不证明 NIEL 已分离、真实气体 W/F 适用、跨平台分布相同或完整事件输出 schema 已完成。
S2d 需补齐 Edep_total/NIEL/Eion、primary/surviving 输出和有效配置 manifest；实际生产还须
独立审阅本实现并明确低均值处理、事件级误差容差及后续阶段授权。
