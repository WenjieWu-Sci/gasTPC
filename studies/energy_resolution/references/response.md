# S4-2b 离线 response CLI、CSV 与 manifest schema

入口：[`tools/run_response.py`](../tools/run_response.py)；实现：
[`offline_response.py`](../offline_response.py)。流程为
`run_steps/run_events → 显式布局与 mask → 合成输运扩散 → 真值区域 → 配对 ENC`。
本 schema 只描述离线响应，**不是完整 Geant4 run manifest**，不消费未闭合 12 点，
不从 sensitive/veto 推导可读性，不重新进行 W 电离或 Fano 抽样。

## 1. 输入与 CLI

必需参数：

```text
--run-steps FILE --run-events FILE
--run-steps-sha256 HEX --run-events-sha256 HEX
--source-config FILE --source-run-id ID
--layout FILE --layout-config FILE --mask FILE
--response-config FILE --output-dir NEW_DIR [--repo-root DIR]
```

两个预期 CSV hash 都必须显式给出并与实际文件字节一致。`run_steps` 严格为
`eventID,trackID,pdg,x_mm,y_mm,z_mm,edep_keV,n_e,creator,niel_keV,eion_keV,n_e_primary,drift_cm`。
`run_events` 使用既有事件列，允许末尾追加 `primary_count`。读取配套 events 文件是为了保留
零沉积事件并核对 n_hits/总能量/电子数，而不是只扫描 steps 中出现的事件。

`source_config` 的 gas 和 gas_pressure_bar 必须与 synthetic response 一致。
源场强与响应输运场强都记录；不同时明确标为
`SYNTHETIC_RESPONSE_TRANSPORT_NOT_SOURCE_FIELD_REPLAY`，不能冒充源场复现。
布局文件、嵌入配置快照、外部 layout-config 和 mask 的 hash/内容必须相互一致，
cell 的 readable 逐项等于 mask。sensitive/veto、channel、position 和 raw/名义坐标保留在布局身份中。

`offline-response-config-v1` 要求：
`response_id,synthetic=true,gas,w_value_eV,fano_factor,attachment_mode,transport,
region_fraction,diffusion_seed,enc_seed` 和三个积分精度参数。
Ar/Xe W/F 固定为已采用 26.4 eV/0.16、22.0 eV/0.15；F 仅作来源记录。
`attachment_mode=zero` 强制每 hit primary=surviving；`from_input` 仅用于显式合成账本测试。
输出目录必须新建或为空，不能覆盖旧响应。

## 2. 输入校验与事件状态

- eventID 规范化后必须唯一；steps 必须引用已知事件，完全重复行、缺列、额外列、
  非有限值、非 canonical 整数、primary<surviving、负 drift 均拒绝。
- 每事件 `n_hits` 等于 step 行数；Edep/NIEL/Eion 总量等于 step 和，
  primary/surviving 总量精确相等。能量文本舍入容差明确为
  `0.001 keV + 1e-6*|expected|`，不用于电子整数守恒。
- 每 hit 要求非负 Edep/NIEL/Eion 且 `Edep=NIEL+Eion` 在上述文本容差内；
  `n_e` 是 surviving，`n_e_primary` 是完整生成分母。
- `OK`：区域达到目标，可进入后续峰统计；`REGION_UNATTAINABLE`：所有可读 qbar 不足，
  不归一化、不产生 qhat/Ehat；`ZERO_DEPOSITION`：零 hit/零总量；`ZERO_PRIMARY`：有显式记录
  但完整生成分母为零。后三者均保留事件行且 `peak_eligible=false`。
- 无效输入使整个 CLI 非零失败；成功 manifest 的 `input_rejected_events=0`。
  `requested_events` 是离线请求的事件行数，`completed_events` 包括物理选择失败和零事件。

## 3. 响应、账本与输出 CSV

每 step 以位置和 drift_cm 计算 `sigma=CT*sqrt(drift_cm)`，对**全部布局 cell**求凸高斯概率。
本版 `candidate_rule=NONE`，没有候选裁减、丢尾或把近似概率当精确值；
outside 为平面减去全部 cell 的概率。σ=0 和共享边使用 S4-2a 唯一 cell_id 归属。
积分误差估计、闭合残差、积分评估次数和 `len(cells)*len(steps)` 均记录。

复用 S4-1 条件 multinomial、完整 primary 区域分母、最小可读 qbar 前缀及 PCG64 派生。
互斥账本为：所选可读 + 未选可读 + 不可读 + 面外 + attachment = primary；
不可读不再重复计入面外。区域损失与物理收集效率分开。

`response_events.csv`（`offline-response-events-v1`）每事件一行，包含：
事件/响应身份、status/failure_reason、hit_count、Edep/NIEL/Eion、primary/surviving/attachment、
选择掩码、M、期望/实际各类电荷、qhat0/qhat70/noise_sum、Ehat0/Ehat70、
守恒残差、积分诊断和各占 primary 比例 JSON。仅 `OK` 有 qhat/Ehat：
`Ehat_keV=W_eV*Qhat/1000`。

`response_cells.csv`（`offline-response-sparse-cells-v1`）只含所选 cell：
event_id/response_id、cell_id/channel/position/role、qbar_e、enc0_e、noise_e、enc70_e。
ENC0/70 共用同一分配和预选掩码；每选中 cell 每事件一次 Normal(0,70²)，负值不裁剪。

## 4. `offline-response-manifest-v1`

manifest 包含：

- `manifest_kind=OFFLINE_RESPONSE_ONLY_NOT_GEANT4_RUN_MANIFEST` 和
  `source_geant4_manifest_status=OPEN_NOT_CONSUMED`；
- steps/events/source-config/layout/layout-config/mask/response-config 的路径与 SHA256，
  以及独立的 canonical transport hash；
- 布局/mask 状态和 cell 身份、W/F/ENC、区域/候选规则、扩散与 ENC seed 及派生；
- 请求/完成/各状态/输入拒绝计数和 primary/surviving/attachment 总数；
- Python/NumPy/SciPy 版本、code revision、git status entries 和实现源文件 hash 的
  dirty provenance；dirty 证据不是干净发布声明；
- 两个输出 CSV 的行数与 SHA256。

`response_manifest.sha256` 保存 manifest 自身哈希，避免自引用。manifest 不写墙钟时间或
输出目录，因此同输入、同代码状态、同 seed 的 events/cells/manifest 可逐字节重放。
性能耗时只写独立验证结果。完整 Geant4 运行身份、实机 mask/横向边界、真实输运与
生产级大面候选裁减仍是后续 gate。
