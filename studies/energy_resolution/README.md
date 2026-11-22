# 能量分辨率研究入口

**新 agent 首先阅读 [当前权威 handoff](../../.codex/handoffs/energy-resolution-20261118.md)。**
该文件是当前状态、待审 gate、实际结果和下一步顺序的唯一维护入口；
旧聊天和逐日执行流水不是接手依据。

## 科学合同

- [PLAN.md](PLAN.md)：唯一科学方案正文；规划时的历史状态不代表已获结果。
- [CONTRACTS.md](CONTRACTS.md)：已审模型与输出合同，不是物理运行验收。
- [核心 pilot 运行约定](references/core-pilot.md)、
  [布局 schema](references/layout.md)、
  [离线 response schema](references/response.md)。

## Ar/Xe 历史实施状态（2026-11-21）

- 实施 checkout：`imp-ubuntu:/home/wuwenjie/gasTPC`，分支 `study/energy-resolution`。
- 物理基线 HEAD：`0194284f43925b0ae9b30a469db8837a3f05d367`；读取时重新核查实际 HEAD。
- `bc317a81a722bca7abd0dc541fadaac5dae44635`（Ar 10 bar 输运）和
  `0194284f43925b0ae9b30a469db8837a3f05d367`（10 bar 沉积/响应）已通过 Codex 快速核对（限 Ar pilot 证据）。
- `bf798ae2e3579383546157804171f7c7d2c73e00` 的共享边/顶点修复已获独立 Kimi **PASS**（46 项及全部反例，旧结果未改）；首批 pilot 整体不因此自动 PASS。
  证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/review-s5-boundary-bf798ae-20261120/evidence/review-summary.json`。
- `6f840ef6540f906d911efafcc7cb257879e3b3bd` 是未使用的 paused WIP；S4-2c 已停止。
- 完整 12 点、实机 mask/横向边界、NvDEx-100 工程图和最终 alpha 门槛仍未完成。

## 当前实际结果

- [⁸²SeF₆ 大场笼 0νββ 能谱与通道 ENC](diagnostics/sef6-large-enc.md)：890 mm 活性直径、1600 mm 漂移、900 mm 读出，10,000 个全能且可收集事件，1% 主峰 ENC 交点 75.17 e⁻（95% 71.92–79.26）。

- [纯 Xe 等统计量 Q 值能谱](diagnostics/xe-q1000-report.md)：两核素各取 1000 个全能且可收集事件，直接从谱测 FWHM 并用配对 bootstrap 估计误差。¹³⁶Xe 的 20/30 e⁻ 低于 1%，40 e⁻ 尚未分开；⁸²Se 三档主峰均低于 1%，弱尾部极大值使严格全谱判定未闭合。

- [纯 Xe 10 bar、75 V/cm 的双电子 ENC 扫描](diagnostics/xe10bar-qpair-enc.md)：每点 50，真值全能 11/50、4/50；入峰 11、3。四档配对结果与条件性模型预测分列。

- [1 bar 六类各 50 事件](diagnostics/s5-core-pilot.md)：
  alpha ENC70 FWHM 为实验室 0.7705%、大场笼 1.2608%；
  Q 单/双电子全能率均为 0，不支持 alpha 门槛。
- [Ar 10 bar 输运点](diagnostics/ar10bar-200Vcm-transport.md)：
  RUN_COMPLETE，vd=0.1553 cm/us、CT=1.189674399605466、CL=0.44112482810759535。
- [10 bar 六类各 50 事件及 1 bar 对照](diagnostics/s5b-ar10bar.md)：
  C/D/E/F 气体全能率提高到 44%/28%/28%/24%；
  alpha ENC70 FWHM 为 0.4037%/0.8620%，但 Q 电子仍未完全包容，不扩 500。

结果 JSON/CSV 和图位于各报告同级目录；原始大输出只在
`/home/wuwenjie/Data/gasTPC-energy-resolution/` 的独立 run 目录，不覆盖旧证据。

## 已通过的基础阶段

- [S2c-1 电离诊断](diagnostics/ionization-moments-s2c1.md)、
  [S2c-2 事件级电离](diagnostics/s2c2-event-ionization.md)、
  [S2d-1 NIEL/Eion](diagnostics/s2d1-energy-schema.md)、
  [S2e-1 EOS/drift](diagnostics/s2e1-drift-eos.md)。
- [S3-1 阴极半球源](diagnostics/s3-1-cathode-hemisphere.md)、
  [S3-2 双电子发生器](diagnostics/s3-2-double-beta.md)。
- [S4-1 矩形/ENC 核心](diagnostics/s4-1-synthetic-response.md)、
  [S4-2a 布局/凸积分](diagnostics/s4-2a-layout-geometry.md)、
  [S4-2b 完整离线响应](diagnostics/s4-2b-offline-response.md)。
- [NMAX=100 代表点](diagnostics/magboltz-nmax100.md)：证据完整性 PASS，
  不代表输运精度提案或完整矩阵通过。

## 脚本、测试与恢复

- 六类 pilot runner：[run_core_pilot.py](tools/run_core_pilot.py)。
- 电子级响应：[pilot_response.py](pilot_response.py)。
- 沉积/响应对照：[compare_s5b.py](tools/compare_s5b.py)、
  [compare_s5b_response.py](tools/compare_s5b_response.py)。
- Magboltz：[magboltz_representative.py](tools/magboltz_representative.py) 和
  [extract_magboltz.py](tools/extract_magboltz.py)。
- 当前回归：[test_core_pilot.py](../../tests/test_core_pilot.py)；
  纯 C++ 配置/seed 测试见[根 README](../../README.md#focused-parameter-tests)。

先核查 HEAD、工作树、活跃进程和输入 manifest/hash，再阅读对应报告。
未经批准不安装依赖、不扩 500、不启动完整矩阵或正式生产；
由 Codex 接手，所有修改形成逻辑 commit，经独立审阅后推进，不 amend/push/merge。
