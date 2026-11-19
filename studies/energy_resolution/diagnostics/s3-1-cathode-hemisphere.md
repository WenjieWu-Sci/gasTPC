# S3-1：阴极中心单粒子半球均匀源

状态：实现与无事件/单事件诊断验证完成，待独立 Kimi 审阅；不包含双电子、正式生产或其它阶段。
NMAX=100 已 PASS，未启动全 12 点。

## 配置与科学合同

新模式为 `source_mode=cathode_hemisphere`，仅单 alpha/e。
必须显式提供 `source_epsilon_mm`，且满足：

```text
0 < source_epsilon_mm < active_length_cm*10
source_position_cm = (0,0,z_c + source_epsilon_mm/10)
```

缺少、非数值、非有限、零、负值及到达/超过活性长度均明确失败；无隐藏默认 epsilon。
未知 `source_mode` 同样失败。built-in 的 z_c 来自 `DriftGeometryFromConfig`；
GDML 仍强制使用已验证的 `cathode_active_z_cm/anode_active_z_cm`，不另写不相关坐标。
fixed/cone/slit 旧模式保留，未默认开启新模式。

默认 built-in（L=20 cm、电极各 0.1 cm）为 `z_c=-9.9 cm`、活性长度 19.8 cm；
`source_epsilon_mm=1.0` 时源为 `(0,0,-9.8 cm)=(0,0,-98 mm)`。
`PrimaryGeneratorAction` 日志记录 source_mode、epsilon、活性面和实际源 z。
既有 events.csv 的 `x0/y0/z0/theta_deg/phi_deg` 用于读回，无多 primary 改造。

方向严格使用：

```text
mu = cos(theta_z) ~ U(0,1)
phi ~ U(0,2*pi)
direction = (sqrt(1-mu^2)cos(phi), sqrt(1-mu^2)sin(phi), mu)
```

theta 从 +Z 量起，范围 0..pi/2；不是 theta 均匀，也不是 Lambert 加权，无掠角截断。
实现显式先抽 mu、再抽 phi，避免函数参数求值顺序影响可预测随机序列。
G4 使用独立的 G4UniformRand 流，电离继续使用私有 `std::mt19937`。

## 无事件验证

### 方向与位置（`tests/test_cathode_hemisphere.cc`）

- **400155 项检查通过**，包括源位置、epsilon 缺失/非法/边界、方向单位向量、
  mu/phi 定义域、同 seed 重放和不同 seed 非退化差异。
- 使用 200000 个样本（seed=12345）检查 `cos(theta_z)` 而非 theta：
  `mu_mean=0.500312`（目标 0.5），`mu_variance=0.0830281`（目标 1/12≈0.0833333）。
- `phi_mean=3.13675`（目标 π≈3.14159），`phi_variance=3.28712`（目标 π²/3≈3.28987）。
- 10×10 mu/phi 分箱最大标准正态偏差 `max_bin_z=2.89906`，均小于 6；
  均值/方差均在各自 6 个 MC 标准误内。原始聚合见 `s3-1-direction-summary.json`。

### G4 RNG 与配置（`tests/test_cathode_hemisphere_g4.cc`）

- **75 项检查通过**：G4 同 seed 重放、不同 seed、方向流与电离私有流隔离、
  epsilon 缺失/零/边界、未知模式、有效新模式及 fixed/cone/slit 兼容。
- G4 测试先建立 run manager/PhysicsList，不生成事件；引擎为 MixMaxRng。
- 参数求值顺序修复同时应用于生产与测试，重放验证的是相同 mu→phi 顺序。

## 构建与单事件读回

证据目录：`/home/wuwenjie/Data/gasTPC-energy-resolution/s3-1-cathode-hemisphere-5ywPeA/`。

- 重新 CMake configure 后，Geant4 11.4/GCC 13.3 parallel=2 构建链接成功。
- **1 个无场 100 keV alpha 事件**完成，15 个 step，退出码 0；不是 pilot。
- 读回源位置 `x0=0,y0=0,z0=-98 mm`；方向 `theta=23.41°`（位于 +Z 半球），
  `phi=-50.1957°`（等价于 309.8043°，与 0..2π 周期一致）。
- 事件 `edep_total=100 keV`、NIEL=9.06596 keV、Eion=90.934 keV，
  primary=surviving=3453。energy/drift schema 与 `0<=drift<=19.8 cm` 检查通过。
- 既有 35、50+111、420086 项回归全部通过。

## 复现与限制

配置入口：`source_mode=cathode_hemisphere`、`source_epsilon_mm=1.0`，场强为 0 仅用于诊断。
方向测试和 G4 测试均不生成事件；仅上述 1 个事件用于位置/输出读回。
本步不实现双电子，不处理其联合运动学，不改变几何/P-T-rho、电离、扩散、ENC、
Magboltz 或完整 manifest。源层/窗口衰减和真实源响应仍未建模。
