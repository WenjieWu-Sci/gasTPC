# S2e-1：理想 EOS 密度与阳极活性面漂移距离

状态：WIP 已完成实现和聚焦验证，待独立 Kimi 审阅；不宣称整体 S1/S2 完成。
最终审阅应覆盖 `9cb5d05` 至本交付，暂停提交 `e70aa039` 本身不是 PASS。
S2d-1 既有 PASS 和长程有场轨迹 gate 保留；Magboltz 报告和 12 点安排未改。

## WIP 问题与具体修复

1. 暂停时 GDML fixture 使用单行紧凑 JSON，而项目 `ConfigManager` 是一行一键解析器，
   因而未读入 `geometry_mode=gdml`，错误地走 built-in 默认路径。此次只把 fixture
   改为逐行格式，保留全部缺键、反序、非法数值和越界拒绝断言；不是删除断言或放大容差。
2. 新增 `DriftGeometry.cc` 初次链接未被旧构建目录的 CMake glob 纳入；按项目原方式
   重新 `cmake -S . -B build` 后成功编译链接。
3. 审查发现 GDML 漂移体积原本仍取 GDML 文件材料。现与 built-in 一样显式设置
   `DriftRegion` 的 Ar/Xe EOS 材料；GDML 活跃面仍必须另行给出可验证坐标，不能复用圆柱默认值。
   当前环境未做 GDML 运行读回，配置拒绝和代码路径由聚焦测试/审查覆盖。

## EOS 定义与代表值

名义模型为绝对压强 P、`T=293.15 K`、Z=1 的理想气体；不是实际气体 EOS 验证。
M 使用 Ar 39.948、Xe 131.293 g/mol，常数来自已审阅 `reference_values.json`：

```text
P_Pa = P_bar*100000
R = k_B*N_A
rho_g_cm3 = P_Pa*(M_g_per_mol/1000)/(Z*R*T)/1000
N_cm-3 = P_Pa/(Z*k_B*T)/1e6
```

| 气体 | 1 bar rho (g/cm³) | 10 bar rho (g/cm³) |
| --- | ---: | ---: |
| Ar | 0.00163896982407 | 0.0163896982407 |
| Xe | 0.0053866342523 | 0.053866342523 |

独立 C++ 检查与已审 reference 一致，比较容差 5e-12 仅覆盖参考末位舍入；
同时验证 N、压强关系及非法 P/M/T/Z 拒绝。`DetectorConstruction` 打印实际 EOS、
P/T、rho、N 和材料密度。SF6/SeF6 材料逻辑未改。

## 阳极活性面与 drift_cm

统一 cathode −Z、anode +Z，电子向 +Z 漂移。built-in 圆柱总长 L、电极厚度
`t_a/t_c`（均包含在圆柱内）定义：

```text
z_c = -L/2 + t_c             // 阴极气体侧内表面
z_a = +L/2 - t_a             // 阳极气体侧内表面
L_active = z_a-z_c = L-t_a-t_c
drift_cm = z_a-z_hit_cm
```

逐 hit 严格要求 `0<=drift_cm<=L_active`，越界/非有限值显式失败，不用 `max(0)` 隐藏错误。
默认 L=20 cm、t_a=t_c=0.1 cm 时 `z_c=-9.9 cm`、`z_a=+9.9 cm`、`L_active=19.8 cm`；
13 cm 配置对应活性长度 12.8 cm。GDML 必须显式提供世界坐标的
`cathode_active_z_cm` 和 `anode_active_z_cm`，缺键、非有限值、反序均拒绝；
其 DriftRegion 材料也显式替换为同一 EOS。

`*_steps.csv` 和 ROOT 每 hit 在旧字段后追加 `drift_cm`，NIEL/Eion/primary/surviving
及旧列含义不变。旧研究以 −Z 为读出面**未迁移**，不声称兼容验证。

## 验证证据

证据目录：`/home/wuwenjie/Data/gasTPC-energy-resolution/s2e1-drift-eos-9sdEDj/`。

- `test_drift_eos`：**35 项通过**，覆盖四种 rho、N、内表面/活性长度、端点/越界、
  非法 EOS、built-in/GDML 配置及 GDML 缺键/反序/非法数值拒绝。
- 既有 50+111 回归及事件电离 **420086 项**通过。
- Geant4 11.4/GCC 13.3 parallel=2 构建链接成功；`DriftGeometry.cc` 已纳入。
- **1 个无场 100 keV α 诊断事件**完成，11 个 step；实际日志给出 Ar 1 bar
  `rho=0.00163897 g/cm³`、`active_cathode_z=-9.9`、`active_anode_z=+9.9`、`L=19.8 cm`。
  `drift_cm` 最小/最大为 **9.79197/9.9 cm**，全部满足活性范围，primary=surviving。
  `tests/check_energy_schema.py --active-length-cm 19.8` 读回通过；NIEL/Eion、旧列、
  summary 和无场退出状态均有效。请求/完成事件数为 1/1，未运行有场长程事件。

## 同名材料一致性补充

独立审阅发现 GDML 可预定义同名 ArGas/XeGas 绕过 EOS。现对预存在同名材料逐项检查
纯元素数、Z、NIST 元素质量、构造输入 A、密度、温度和绝对压强；任何不匹配都抛出
`GasMaterialConflict`，不同名称的历史材料保持兼容。`GetA()` 是 NIST 元素质量，
`GetMassOfMolecule()` 才保留构造输入 A，因此两类 API 都核对，不能只比较名称。
比较只允许从 expected 向 actual 逐次 `nextafter` 最多 4 步，不是比例容差。
独立复审指出旧 `4*epsilon*scale` 并非字面 ULP 后已改为该实现；Ar 1 bar 两侧
均为 1–4 步接受、第 5 步拒绝，NaN/Inf 拒绝。材料检查现为 27 项。
真实 `G4Material` 14 项检查及 `DetectorConstruction::Construct()` 集成检查通过：
同名匹配接受，同名错误密度明确拒绝；GDML DriftRegion 仍统一使用批准 EOS。

## 剩余限制与下一 gate

真实 EOS 适用性、完整 manifest、GDML/ROOT 实机读回、几何与场力轨迹复用仍未闭合。
S2d-1 的有场长程停滞仍是独立 gate，不以本次无场成功掩盖。
后续先修复 Magboltz `extract_magboltz.py` 的 manifest 存在、RUN_COMPLETE、returncode=0、
stdout SHA256 消费边界及反例；复审后才评估两个 NMAX=100 点，全 12 点暂不批准。
