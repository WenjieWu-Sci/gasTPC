# gasTPC 能量分辨率研究 — 当前权威交接文档

更新：2026-11-22。本文替代此前的逐日执行流水，供新 agent 无需原聊天即可接手。
科学方案仍以 [PLAN](../../studies/energy_resolution/PLAN.md) 为唯一正文，
模型/输出约定以 [CONTRACTS](../../studies/energy_resolution/CONTRACTS.md) 为准；
本文只记录当前状态、已获证据、未闭合 gate 和恢复顺序，不改写科学合同。

**最新 ⁸²SeF₆ 大场笼。** 由 CDR 推算的 890 mm 活性气体直径、1600 mm 漂移、900 mm 名义读出，1.0 MPa、400 V/cm，体积 4π 双电子。1469 个新事件中 1000 个全能且收集成功；主峰 1% ENC 交点 78.09 e⁻（95% 68.73–90.55）。除 ENC0 的弱尾峰外，非零 ENC 各档严格单峰。正式目录、条件及证据见[修正几何报告](../../studies/energy_resolution/diagnostics/sef6-large-enc.md)。旧 1200 mm 的 SeF₆ 结果是历史版本 d73b4f7。下列 Ar/Xe 研究继续沿用其原几何合同。

## 1. 先读与当前物理基线

新 agent 按以下顺序阅读：

1. 本文件；
2. [PLAN](../../studies/energy_resolution/PLAN.md)；
3. [CONTRACTS](../../studies/energy_resolution/CONTRACTS.md)；
4. [研究入口 README](../../studies/energy_resolution/README.md)；
5. 与当前任务直接相关的阶段报告，而不是旧聊天。

本节以下为 Ar/Xe 历史运行状态。当前 ⁸²SeF₆ 修正几何成果以发布后的 main 为恢复入口，代码、数据与版本见页首报告。Ar/Xe 历史快照如下：

- 主机/用户：`imp-ubuntu` / `wuwenjie`。
- 唯一实施 checkout：`/home/wuwenjie/gasTPC`。
- Ar/Xe 历史实施分支：`study/energy-resolution`。
- Ar 结果版本 `0194284`，Xe 小样本执行版本 `99bc204`，Xe 等统计生产基线 `e63a709`。
- 分支工作树干净，无本研究活跃计算进程。
- 本文是独立 docs commit；提交后 HEAD 会前移，恢复时必须重新执行 `git rev-parse HEAD`，
  不把文档中的物理基线误当作永远最新的 HEAD。
- 所有代码、分析、测试和项目 Git 操作均在 Linux/imp-ubuntu 执行；Mac 仅作协调，
  不创建 Mac 环境、代码镜像、SSH mount 或批量数据副本。

当前由 Codex 接手协调、实施及对既有结果的审阅。历史审阅结论保留原归属。

## 2. 任务目标、最终交付与当前差距

### 2.1 科学目标

最终希望回答：实验室 98 芯片、活性漂移 130 mm 的 Am-241 5.486 MeV alpha，
需要达到怎样的 FWHM，才能在明确理想假设下条件性外推到直径 1.2 m、
活性漂移 1.6 m 大场笼的 Qββ 双电子 **1% FWHM** 目标。

需交付的不是单一百分比，而是：

- 单 alpha/e 与 Xe136/Se82 双电子的沉积、逃逸、收集和响应谱；
- 数值 `FWHM/E_peak`、高斯等效 `R_sigma=2.355*sigma/mean`、M 和效率；
- ENC=0/70 配对、输运/区域敏感性、独立事件统计误差；
- lab alpha 到大场笼 Q 双电子的条件性映射及 alpha 门槛；
- 若无可行门槛，明确给出不可行原因，而不是伪造数值。

`E_peak` 必须来自同一选样能谱的明确峰位估计，FWHM 为同谱数值半高全宽。
`R_sigma` 是总体均值/标准差的高斯等效诊断，不能替代非高斯或混合谱的真实 FWHM。
多峰、半高交点不唯一或样本不足时应标为未定义。

### 2.2 当前不能给可靠 alpha 门槛

现有 1 bar 和 10 bar pilot 已证明：Q 单/双电子仍受逃逸和非全能混合谱主导，
样本仅 50 事件/点，区域使用 MC qbar 代理。当前不能给可靠的实验室 alpha 门槛，
也不能把 alpha 自身的达标宽度直接当成 Qββ 达标证明。

简式仅在固定气体、相同 ENC、完整收集且只有 Fano+ENC 时适用：

```text
R_alpha,required^2 = R_F,alpha^2
  + (Q/E_alpha)^2 * (M_alpha/M_beta) * (R_goal^2 - R_F,beta^2)
R_goal = 0.01, E_alpha = 5486 keV
```

存在损失、能量混合或变掩码时必须使用完整响应，不能硬套简式。
零噪声 beta 已超过 1% 或数据不足时，允许且应当输出“无可行门槛”。

## 3. 修改、审阅与运行纪律

- 所有修改形成可审查的逻辑 commit；独立审阅并记录 verdict 后才推进对应 gate。
- 不 amend、不 push、不 merge；不 reset/rebase 已供审阅的历史。
- Ar 输运 `bc317a8` 和沉积/响应 `0194284` 的 pilot 证据已通过 Codex 快速核对，范围与证据见[本轮报告](../../studies/energy_resolution/diagnostics/xe10bar-qpair-enc.md)。
- 共享边/顶点修复 `bf798ae2e3579383546157804171f7c7d2c73e00` 已获独立 Kimi **PASS**：
  46 项及全部反例通过，旧结果未改；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s5-boundary-bf798ae-20261120/evidence/review-summary.json`。
  首批 pilot 整体不因此自动 PASS。
- `6f840ef6540f906d911efafcc7cb257879e3b3bd` 是已停止、未用于 pilot 的 paused WIP，
  不是已接受实现，不恢复候选裁减。
- 未经明确批准不安装/升级依赖、不扩大事件数、不启动完整输运矩阵或正式生产。
- 计算异常时保留日志和失败现场，可继续独立点，但不得挑选成功事件掩盖失败。
- 原始大输出只写新的 Data 目录；Git 只保留脚本、精简报告、索引、hash 和必要小图。
  不覆盖旧结果，不把失败重跑写成首次成功。

## 4. 固定科学合同

### 4.1 气体、条件和完整计划矩阵

完整计划为纯 Ar/Xe × 绝对压强 1/10 bar × 实际场强 75/200/450 V/cm，共 12 点，
温度 293.15 K、B=0、Z=1 理想 EOS。不能将理想 EOS 声称为真实气体 EOS 验证。

- Ar：W=26.4 eV，F=0.16；Xe：W=22.0 eV，F=0.15。
- Ar/Xe 基线 attachment=0，忽略复合，不在后处理再次 W 换算或 Fano 抽样。
- 目前只有 Ar 1 bar/200、Ar 10 bar/200 和 Xe 10 bar/75 的代表性诊断，
  与完整 12 点矩阵仍有明显差距。
- Xe 10 bar/75 的 NMAX=100 CT/CL 统计误差约 10.83%/11.46%，精度提案未通过；
  不以 brute-force 延长计算掩盖不足。
- 完整矩阵必须另行依据、预算和阶段授权，不能自动启动。

### 4.2 电离、能量和随机流

- C++ 只在事件末尾以 Eion 进行一次总整数电离；Ar/Xe primary=surviving。
- 总量 Gaussian-round/clamp 仅允许声明精度域：
  `mean>=1000`、`F*mean>=100`、`mean>=100*F`；域外明确拒绝。
- 再以各 step 的 Eion 权重条件 multinomial 分配，保持总整数和局部协方差；
  后处理不重复 Fano。
- `Edep_total=NIEL+Eion`；电离使用 Eion 而非原始总沉积。
- `n_e_primary` 为完整生成分母，`n_e_surviving`/CSV `n_e` 为扩散前 surviving 输入。
- Geant4、候选发生器、电离、扩散和 ENC 随机流分开记录 seed、引擎和派生规则。

### 4.3 源与几何

- 单 alpha/e：阴极气体侧中心加显式 epsilon，方向严格 `cos(theta_z)~U(0,1)`、
  `phi~U(0,2π)` 的 +Z 半球均匀，不按 theta 均匀或 Lambert 加权。
- 双电子：轻 Majorana 领先阶参考模型，T2=Q-T1，包含动量、能量、Fermi-Coulomb 形状
  和 `1-beta1*beta2*u` 角关联。先抽完整候选的 T1/u/4π 整体取向，
  仅当两条 `dz>0` 才接受；拒绝则整候选重抽，不能独立重抽、反射或固定角平分线。
- 实验室理想模型：98 位置档案、12 mm 正六边形 cell、活性漂移 130 mm。
- 大场笼理想模型：直径 1200 mm、活性漂移 1600 mm、12 mm cell。
- 实机 readable mask、98 横向气体边界和 NvDEx-100 工程图未确认；
  sensitive/veto 不等于 readable，不能把 ideal mask 冒充实机。
- 宏观 G4 场力在 pilot 中关闭，场只进入后处理输运，避免已知有场长程跟踪问题。

### 4.4 区域、扩散和 ENC

- 区域目标为完整 primary 的 99.99%，99.9%/99.999% 为敏感性接口；
  不可达为 `REGION_UNATTAINABLE`，不归一化补回损失。
- 面外、不可读、未选可读、attachment 和区域截取损失分账，零分母不进入峰统计。
- 当前最小 pilot 使用逐 surviving 电子读出面高斯位移和 cell 归属；
  区域采用无噪声实际计数的 **MC qbar 代理**，不是 S4-1 的解析 qbar 积分。
  这是必须保留在报告中的近似限制。
- 每个选中 cell、每事件一次独立 `Normal(0,70^2)` e− 噪声，负值不裁剪；
  ENC0/70 共用沉积、分配和预选掩码。
- `Ehat_keV=W_eV*Qhat/1000`；W 只用于最终能量换算，不重新生成电子。

## 5. 工具与运行环境（不要重新安装）

- Geant4 11.4.0 环境：
  `/home/wuwenjie/software/install/geant4/11.4.0-gcc13-release-mt/bin/geant4.sh`。
- 可执行：`/home/wuwenjie/gasTPC/build/gasTPC`。
- CMake 3.31.11、GCC/G++ 13.3；构建使用既有环境，不重新安装。
- 实际 Python：`/home/wuwenjie/nvdex-tpc-readout-analysis/.venv/bin/python`，
  Python 3.12.3、NumPy 2.5.3、SciPy 1.18.1。
- Magboltz 11.21 根：`/home/wuwenjie/software/magboltz/11.21/`。
- 二进制：`bin/magboltz-11.21`，SHA256
  `4ab883f7cdd44acb032495f56ed274f33c4031ef68a816cb20931efad2f5117a`。
- 源文件：`source/magboltz-11.21.f`，SHA256
  `efa3244aa7c033872864997ee005b50d3732a59080e3957d13be9bf6d9569cbc`。
- Fortran：gfortran-13 13.3.0。官方索引为 11.21，源头部写 11.20 的历史差异已记录。

## 6. 已完成阶段、最新可审提交与状态

下表只保留当前接手所需提交；更旧执行细节由 Git 历史和链接报告获得。
“PASS”仅指对应阶段独立审阅通过，不等于整体科学目标完成。

| 阶段 | 最新可审 revision/状态 | 报告或入口 |
| --- | --- | --- |
| S0 建档与方案 | `e017e952f934e239fffc8a89afaf83ed45123da6`，PASS | [PLAN](../../studies/energy_resolution/PLAN.md) |
| S1 合同子交付 | `7561588898ef2d4c46af903696e8ad7e21420af8`，合同 PASS；整体输入 OPEN | [CONTRACTS](../../studies/energy_resolution/CONTRACTS.md) |
| S2a 有效 W/F | `4f8567f50b993af0b0218a5d7511da22e8b2c626`，PASS | [根 README](../../README.md#effective-ionization-configuration) |
| S2b 可复现种子 | `766931c03c55a9ac3cc9d399d7c7637711a7eb3f`，PASS | [种子约定](../../README.md#reproducible-random-streams) |
| S2c-1 电离诊断 | `722d97d42083ac5233856c38dad36b939e6e67d5`，PASS | [诊断](../../studies/energy_resolution/diagnostics/ionization-moments-s2c1.md) |
| S2c-2 事件电离 | `f93e20fb419f24b45cda1e3ea9d8519a6ea82b27`，PASS | [报告](../../studies/energy_resolution/diagnostics/s2c2-event-ionization.md) |
| S2d-1 NIEL/Eion | `9cb5d05b612768407bf0b7ba3b8136e4bbec0975`，PASS | [schema](../../studies/energy_resolution/diagnostics/s2d1-energy-schema.md) |
| S2e-1 EOS/drift | `81904230e6f65721872b9264c2ff77d3b97614ce`，PASS | [报告](../../studies/energy_resolution/diagnostics/s2e1-drift-eos.md) |
| NMAX=100 代表点 | `8d80eb9de317d9b081c216ef0a9ea71b7c33bc1d`，证据完整性 PASS，精度未达提案 | [报告](../../studies/energy_resolution/diagnostics/magboltz-nmax100.md) |
| S3-1 阴极半球源 | `cfbf914b6d74e3a70e7b866ac338fd0982191c6c`，PASS | [报告](../../studies/energy_resolution/diagnostics/s3-1-cathode-hemisphere.md) |
| S3-2 双电子发生器 | `8079e71fe8f5365ec61eeefbbf364e60abf8f0b1`，PASS | [报告](../../studies/energy_resolution/diagnostics/s3-2-double-beta.md) |
| S4-1 矩形/ENC 核心 | `94ba912035d97c66f8ce812d338bf558112012a0`，PASS | [报告](../../studies/energy_resolution/diagnostics/s4-1-synthetic-response.md) |
| S4-2a 布局/凸积分 | `f900920052524107b842e747c18b4adf33f43008`，PASS | [报告](../../studies/energy_resolution/diagnostics/s4-2a-layout-geometry.md) |
| S4-2b 离线 response | `91de95fce4eedfe3fae07ce5e48ba8a18cb3a7a5`，PASS | [报告](../../studies/energy_resolution/diagnostics/s4-2b-offline-response.md) |
| 首批 6×50 pilot | `602a44d238689c471f43a4f41b1c05bac6546fe3`，物理证据其余通过，接口曾 NEEDS_FIX | [报告](../../studies/energy_resolution/diagnostics/s5-core-pilot.md) |
| 最新边界修复 | `bf798ae2e3579383546157804171f7c7d2c73e00`，46 项及全部反例通过，**PASS** | [验证](../../studies/energy_resolution/diagnostics/s5-boundary-rerefix-validation.json)；[独立证据](../../../../../home/wuwenjie/Data/gasTPC-energy-resolution/review-s5-boundary-bf798ae-20261120/evidence/review-summary.json) |
| Ar 10 bar 输运 | `bc317a81a722bca7abd0dc541fadaac5dae44635`，RUN_COMPLETE，**快速核对 PASS** | [报告](../../studies/energy_resolution/diagnostics/ar10bar-200Vcm-transport.md) |
| Ar 10 bar 沉积/响应 | `0194284f43925b0ae9b30a469db8837a3f05d367`，**pilot 证据快速核对 PASS** | [报告](../../studies/energy_resolution/diagnostics/s5b-ar10bar.md) |

### 6.1 已有验证强度及其边界

- S2c-2 有 420086 项事件电离/守恒/统计检查；S3-1 有 400155 项方向检查和 75 项 G4 检查。
- S3-2 有 319932 项发生器检查和 16 项 G4 检查，条件角逆 CDF 边界已闭合。
- S4-1 有 109 项矩形/multinomial/区域/ENC/seed 检查；
  S4-2a 有 56 项凸积分和布局检查；S4-2b 有 47 项端到端检查及 9 个反例。
- 首批 pilot 有 42 项检查，最新共享边/顶点版本有 46 项检查；
  另有 40000 电子抽样与 multinomial 对照。
- 这些数量验证的是软件/统计合同，不等同于物理性能验收，也不替代独立事件统计。
- NMAX=100 的证据目录、manifest 和抽提完整性已审，但 Ar CT/CL 约 1.35%、
  Xe 约 10–11% 的统计误差未满足原精度提案，不能标为精密气体表。
- 各 PASS 均只覆盖其提交范围；独立 detached worktree 审阅不替代实施 checkout，
  不能把“测试通过”自动升级为下一阶段授权。

## 7. 已获得的实际物理结果

### 7.1 Ar 1 bar：A–F 各 50 个实际事件

- A 实验室 alpha 的区域 OK=23/50，ENC70 `R_FWHM=0.7705%`；
  B 大场笼 alpha 的区域 OK=50/50，ENC70 `R_FWHM=1.2608%`。
- 对应 ENC70 `R_sigma`：实验室 0.5698%，大场笼 1.1741%；
  ENC0 的 `R_FWHM` 分别为 0.3669% 和 0.2273%。
- 平均 M：实验室 31.30，大场笼 274.38，显示漂移距离增大显著增加 ENC 通道数。
- C/D 单电子和 E/F 双电子的气体全能率均为 0，平均逃逸约 84–93%；
  不支持数值 alpha 门槛。
- 全部 300 个响应实际电荷守恒误差为 0，42 项首批检查通过。
- 数据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s5-core-pilot-65Feod/analysis-final2/`。

### 7.2 Ar 10 bar 输运点（bc317a，已核对）

- 纯 Ar、绝对 10 bar、200 V/cm、293.15 K、NMAX=100，单 CPU。
- RUN_COMPLETE，自动 EFINAL，无替代值/失败重试；wall=3663.68 s，末 bin=0，stderr 为空。
- vd=0.1553 cm/us；CT=1.189674399605466、CL=0.44112482810759535 mm/sqrt(cm)。
- CT/CL 误差约 0.449%/0.459%。manifest/stdout SHA 校验后抽提。
- 数据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-ar10bar-200Vcm-PAXCyd/`。

### 7.3 Ar 10 bar：A–F 各 50 个实际事件

- 气体全能率：A/B=100%/100%，C=44%，D=28%，E=28%，F=24%。
- 区域 OK：A/B=50/50，C=38/50，D=25/50，E=50/50，F=45/50。
- alpha ENC70 `R_FWHM`：实验室 0.4037%，大场笼 0.8620%；
  对应 `R_sigma` 为 0.4035% 和 0.8021%。
- 平均 M：A=12.92，B=107.50，C=475.61，D=592.88，E=451.52，F=566.40；
  Q 单/双电子的大 M 与非全能混合谱必须一起解释。
- C–F 区域成功率提高不等于气体全能；非全能混合谱仍宽，不支持门槛，不扩 500。
- 全部 300 个响应守恒误差为 0；响应使用 10 bar 匹配 vd/CT/CL，不复用 1 bar 参数。
- 数据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s5b-ar10bar-XDIhwZ/analysis-10bar-final3/`。

### 7.4 Ar 10 bar 全能双电子的电子学预算（2026-11-21，Codex 只读复算）

读取 §7.3 Data 下 E/F 的 response_events.csv，以现有真值判据
`abs(edep_keV-Q)<=max(1 keV,0.001*Q)` 并要求 status=OK。
Xe136、Se82 分别为 14/50、12/50，M 均值 547.21、644.58。
以 N=Q/W、W=26.4 eV、F=0.16 估算，ENC=70 时电子学一项
`2.355*ENC*sqrt(mean(M))/N` 为 4.142%、3.686%。在完整收集、
只计 Fano 与独立 ENC 的模型下，令总高斯等效宽度为 1%，
相应单通道 ENC 预算为 16.07、18.24 e− RMS。这是方差预算；
样本量及真实谱形不足以确定数值 FWHM 或实验室 alpha 门槛。

## 8. 当前主要物理判断

1. 从 1 bar 到 10 bar 显著缩短电子径迹并改善 Q 电子包容，但 Q 电子仍未完全包含。
2. 漂移距离增大显著增加 M 和 ENC 噪声；大场笼 alpha 的 ENC70 宽度高于实验室。
3. 区域 OK、气体全能、最终选择效率和峰宽必须分母分开报告，不能混为单一“效率”。
4. 不能用 Q 附近选窗、窄峰切割或只报 OK 子样本掩盖逃逸混合谱。
5. 50 事件只用于发现主导项和决定下一步，不是最终统计或实机性能预测。
6. 实测 alpha 达标仍须经完整响应和条件性映射验证，不能直接证明 Qββ 的 1% 指标。

## 9. 未完成事项与风险

### 当前第一未验证 gate

Ar 两项与 Xe 先导扫描已完成。[等统计量 Xe 能谱](../../studies/energy_resolution/diagnostics/xe-q1000-report.md)现已完成，每核素 1000 个全能且可收集事件，ENC=20/30/40 e⁻。¹³⁶Xe 20/30 e⁻ 的 95% 上界低于 1%，40 e⁻ 跨界；⁸²Se 三档主峰均低于 1%，弱尾部极大值触发合同的多峰未定义规则。同一报告已补入 ENC=30 e⁻ 时实验室 Xe 单能 α 的 1000 事件条件性对照（0.283% FWHM）；实机迁移仍开放。

### 输运、几何和输出

- 完整 12 点输运未做；Xe 低场误差大，不进行无依据 brute-force。
- 实机 mask、小场笼横向气体边界和 NvDEx-100 工程图未确认。
- 完整 Geant4 run manifest 未闭合；ROOT 实机运行读回未执行，GDML 兼容只覆盖已测约束。
- 旧 98 边缘/坐标资料不能自动升级为已验证工程事实。

### 统计、跟踪和模型

- 当前只有 50 事件/点，区域使用 MC qbar 代理；KDE/FWHM 和小 N 条件性谱不稳定。
- 有场长程低能电子曾 15 s 超过 569 万 step，而无场约 0.43 s；
  不得静默重跑掩盖，轨迹复用和场力影响仍是独立 gate。
- 旧低能事件超出电离 Gaussian 精度域会拒绝，不能改成静默取整。
- 复合、真实源层/窗口、DECAY0、完整核修正、阈值/波形/增益和真实重建未建模。
- 完整单 alpha/e 能量曲线、双电子对照和最终 alpha 门槛尚未交付。

## 10. 新 agent 的具体下一步顺序

1. 优先查阅上述等统计量报告。当前开放判断为 ¹³⁶Xe 的 40 e⁻ 边界、⁸²Se 的低能弱结构及实机外推，任何新统计或新物理点另定范围。
2. **其余敏感性。** 后续可经协调在同一沉积上做
   ENC0/70、CT/CL ±1σ 和区域敏感性配对，保留事件级相关性。
3. **再完成物理外推。** 补单 alpha/e 能量曲线、bb 对照和条件性 alpha 门槛；
   若零噪声 beta 超 1% 或数据不足，明确输出无可行门槛。
4. **完整矩阵另行授权。** 先给参数依据、精度目标和 CPU/墙钟预算，不自动启动 12 点或生产。

## 11. 关键脚本与最短复现入口

运行前必须先读对应报告和配置，避免盲目重跑长任务。

- 六类 50 事件 runner：[run_core_pilot.py](../../studies/energy_resolution/tools/run_core_pilot.py)。
- 电子级响应/汇总：[pilot_response.py](../../studies/energy_resolution/pilot_response.py)。
- 1/10 bar 沉积对照：[compare_s5b.py](../../studies/energy_resolution/tools/compare_s5b.py)。
- 响应对照：[compare_s5b_response.py](../../studies/energy_resolution/tools/compare_s5b_response.py)。
- Magboltz 输入/运行：[magboltz_representative.py](../../studies/energy_resolution/tools/magboltz_representative.py)。
- manifest 验证后抽提：[extract_magboltz.py](../../studies/energy_resolution/tools/extract_magboltz.py)。
- 当前统计/边界回归：[test_core_pilot.py](../../tests/test_core_pilot.py)。
- 运行约定：[core-pilot.md](../../studies/energy_resolution/references/core-pilot.md)；
  离线 response schema：[response.md](../../studies/energy_resolution/references/response.md)。

最短恢复路径：

1. 核查 HEAD/工作树/进程和输入 manifest/hash；
2. 阅读 `references/core-pilot.md`、1 bar/10 bar 报告及现有 config；
3. 只在新 Data 目录重跑必要分析，优先复用已保存沉积，不重复 Geant4 轨迹；
4. 对 10 bar 响应显式传入匹配 CT/CL/vd，禁止沿用 1 bar 默认值；
5. 用现有测试检查守恒、配对、hash 和边界，再写精简报告。

## 12. 恢复检查、证据预算与停止条件

只读恢复命令示例：

```bash
cd /home/wuwenjie/gasTPC
git status --short --branch
git rev-parse HEAD HEAD^
ps -u wuwenjie -o pid,etime,cmd | grep -E 'gasTPC|magboltz|pilot_response|run_core_pilot' | grep -v grep || true

cat /home/wuwenjie/Data/gasTPC-energy-resolution/s5-core-pilot-65Feod/deposits-manifest.json
cat /home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-ar10bar-200Vcm-PAXCyd/Ar-10bar-200Vcm/manifest.json
sha256sum /home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-ar10bar-200Vcm-PAXCyd/Ar-10bar-200Vcm/stdout.log
```

- 新输出使用 `/home/wuwenjie/Data/gasTPC-energy-resolution/<new-run-id>/`，不得覆盖旧目录。
- 原始 steps/events、候选、逐事件响应和大图仅 Data；Git 保留配置、种子、hash、
  精简 CSV/JSON、必要小图和报告。保存失败原因和请求/完成/拒绝计数。
- 未经新授权不启动计算、安装、500 事件扩展、完整矩阵或生产。
- 完成一个逻辑交付后保持工作树干净，提交并交独立审阅，再决定下一步。
